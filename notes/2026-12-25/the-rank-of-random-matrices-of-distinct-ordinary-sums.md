# The rank of random matrices of distinct ordinary sums

## The probability at every prime

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x$ of order at least $n$ modulo $p$. Write

~~~math
  A=\sum_{i=0}^{n-1}\{0,x^i\}\subseteq\mathbb F_p,\qquad
  M=|A|,\quad S=\ln M,\quad s=S/n,\quad L=\ln(1/s).
~~~

Let $1\le k\le r\le n$. Take an $r$ by $k$ matrix $Y$ with independent entries uniform on $A$, and add any fixed matrix of the same size to obtain $X$. The sampling gives equal weight to each distinct sum, regardless of how many binary words produce it.

**Theorem.** For $s$ sufficiently small, with absolute constants,

~~~math
 \boxed{\displaystyle
   \ln\Pr(\mathrm{rank}_{\mathbb F_p}X\lt k)
       \le -rS+O\left(\frac{rkS}{(r-k+1)L}\right).}                  \tag{1}
~~~

For $r=k$ the same bound holds for $\ln\max_z\Pr(\det X=z)$. We use $\ln 0=-\infty$. For $X=Y$ a zero first column gives probability at least $e^{-rS}$ of rank loss. Thus the leading term is sharp when $k/(r-k+1)=o(L)$.

In particular, fix $B>0$ and $0<\delta<1$. If $k/(r-k+1)\le B$ and the probability of rank loss is at least $M^{-(1-\delta)r}$ for some translation, then $S\gg_{B,\delta}n$. This follows by comparing with (1), which bounds $L$ in the small rate case.

## Counting the possible spaces for a block of coefficients

Use the [joint height theorem (1)](../2026-12-23/one-field-for-linear-relations-between-many-dilates-of-the-power-sums.md#the-finite-statement) and the [doubling bound (5)](../2026-12-23/multiplicative-energy-and-rich-lines-at-every-prime.md#the-maximum-on-each-direction). Since $2S-\ln|A+x^n A|\le S$, we have

~~~math
          \ln|A+A|\le S+O(S/L),\qquad
          1\le d=[K:\mathbb Q]\ll s^{1/3}S/L                        \tag{2}
~~~

for the common field $K$ in that theorem. In particular $\ln n\ll S/L$, since $S\gg n^{1/4}L^{3/4}$ and $L\le\ln n$.

For $2\le h\le 2+3L$ and $1\le j\le h$, the number of $j$-dimensional subspaces of $K^h$ of relative logarithmic Plücker height at most $W$, for $0\le W\ll hS$, is bounded by

~~~math
                    \exp\big(hW+O(h^2 S/L)\big).                    \tag{3}
~~~

Here the height is the sum over places of the log maximum of the absolute values of the maximal minors of a basis, with the normalization of (9) in the joint height theorem. We give the counting details to keep the error uniform in the field.

The case $j=h$ is immediate. Otherwise choose a pivot chart $[I_j\mid D]$ with $u=h-j$ remaining columns, at most $2^h$ choices of chart. Let $O$ be the ring of integers of $K$ and

~~~math
       \Lambda=O^j+D O^u,\qquad N=[\Lambda:O^j],\qquad
       Q(D)=\max\{|\text{minor of }D|\}
~~~

where the empty minor is one. The height is $\ln N+\sum_\sigma\ln Q(\sigma D)$ over all embeddings, counting complex conjugates separately. The finite part follows by local Smith form since the maximal minors generate the determinant ideal of the column module.

For each $\Lambda$ there are at most $N^u$ choices for $D$ modulo integral matrices. In each class the sum of $\prod_\sigma Q(\sigma D)^{-h}$ is at most $\exp(O(dh^2\ln(2h)))$. Indeed distinct embedded matrices have distance at least one in maximum entry norm over all embeddings by the integral norm of a nonzero difference. Pack disjoint boxes of radius $1/3$ around them, using one embedding per complex pair. Inside a box each maximum of minors increases by a factor at most $\exp(O(h\ln(2h)))$ by multilinearity and expansion in the perturbed columns. It suffices to integrate $Q(T)^{-bh}$ at one real or complex place of real dimension $b=1$ or $2$. Cauchy–Binet gives

~~~math
          \det(I+TT^*)\le 2^h Q(T)^2,\qquad
          \int \det(I+TT^*)^{-bh/2}\,dT
             =\prod_{a=1}^j
                \frac{\pi^{bu/2}\Gamma(ba/2)}{\Gamma(b(a+u)/2)}
             \le \exp(O(h^2\ln(2h))).
~~~

For the integral use Lebesgue measure on the $j$ by $u$ matrices. With other rows $R$ fixed, write the last row as $`v(I+R^*R)^{1/2}`$. The determinant gains the factor $`1+\|v\|^2`$ and the Jacobian decreases the remaining exponent by $b/2$. Radial integration and iteration give the product, bounded by Stirling's formula. This proves the packing estimate.

For $\eta>0$ the lattice sum is

~~~math
             \sum_{\Lambda} N^{-j-\eta}
                    =\prod_{i=1}^j\zeta_K(i+\eta)
                    \le (1+1/\eta)^{dj}.
~~~

Indeed the $O$-linear dual under the dot product gives submodules of $O^j$ of the same index by local Smith form. Project onto the last coordinate ideal $\mathfrak a$, with kernel $B\subseteq O^{j-1}$. The index is $N\mathfrak a$ times $[O^{j-1}:B]$, where $N\mathfrak a$ denotes ideal norm. There are $[O^{j-1}:B]$ possible maps from $\mathfrak a$ to $O^{j-1}/B$, since $\mathfrak a$ is locally free of rank one. Induction gives the product, and the Euler factors give $\zeta_K(v)\le\zeta(v)^d$ for $v>1$.

Weight the spaces by the exponential of $-(h+\eta)$ times their height, taking $\eta=d/(W+d)$. The $N^u$ classes leave exactly the weight $N^{-j-\eta}$. The log count is thus at most

~~~math
       hW+O\big(dh^2\ln(2h)+dh\ln(2+W/d)\big).
~~~

This gives (3) by (2), $h\ll L$ and monotonicity of $d\ln(2+W/d)$ in $d$.

## Exposing only enough rows to determine a dependence

It suffices to consider $k/(r-k+1)\le L$, since otherwise (1) is trivial. On rank loss choose a minimal dependent set of $a$ columns. Restricted to those columns, the rows span a space of dimension $a-1$. Their normal $c$ is unique after setting its first entry to one, and all its entries are nonzero. For a square matrix and a prescribed nonzero determinant, use instead the unique normalized normal to the first $r-1$ rows, restricting to its support of size $a$. These restricted rows again have rank $a-1$, as a second independent relation would extend by zeros. The last row must satisfy an affine equation with normal $c$, whose target is fixed once the first $r-1$ rows are known by cofactor expansion.

For independent uniform $V_i$ in $A$ put

~~~math
     \max_z \Pr\left(\sum_{i=1}^a c_i V_i=z\right)=e^{-\lambda S},
     \qquad 1\le\lambda\le a,\qquad q=r-a+1.
~~~

The bounds follow by conditioning on all but one input and by counting the input tuples. Each row condition costs probability at most $e^{-\lambda S}$ once the normal is fixed, since translations only change the target. If $\lambda\ge r/q$, choose $a-1$ independent rows from the homogeneous equations. Exposing them determines $c$. The remaining $q$ conditions have probability at most $e^{-rS}$ in total for this choice, testing the last row last. This covers $a=1$ as well.

Now take $\lambda\lt r/q$, so $a\ge2$. Partition the $a-1$ entries other than the normalized one into

~~~math
           B=\min\{a-1,\max(1,\lfloor q/2\rfloor)\}
~~~

blocks of sizes differing by at most one. Adjoin the normalized entry to each block. Their resulting sizes $h_i$ satisfy

~~~math
        \sum_i h_i=a-1+B\le r,\qquad
        r/q\le h_i\le 2+3(a-1)/q,\qquad
        \sum_i h_i^2\ll rk/(r-k+1).
~~~

Indeed for $q=1$ there is one block. Otherwise $B\le q/2$, so $\lfloor(a-1)/B\rfloor\ge(a-1)/(2B)$. For the upper bound either the blocks are singletons before adjoining the first entry or $B\ge q/3$. The last estimate uses $\sum_i h_i\le 2k$.

Bin $\lambda$ in intervals of width $1/S$ with lower endpoint $\mu$. On each enlarged block the maximum atom is at least $e^{-\lambda S}$ by conditioning outside the block. The log size of its sumset is consequently at most

~~~math
                      \mu S+1+O(h_i S/L).
~~~

Indeed add a fixed representative of each sum to every input in a largest fiber. The results in $(A+A)^{h_i}$ recover the sum by subtracting the fixed fiber value from the linear form, hence recover both inputs. Apply (2).

Since $h_i s\ll Ls$, the joint height theorem applies. The block lies on reduction in some $j_i$-dimensional space of height at most

~~~math
              W_i=(\mu-j_i)S+C h_i S/L .
~~~

Ignore negative bounds. By (3) the log number of choices at fixed $j_i$ is at most $h_i(\mu-j_i)S+O(h_i^2 S/L)$. Fix these spaces. Setting the common entry to one leaves a product of affine spaces of total dimension $J=\sum_i(j_i-1)$ over the residue field. A block whose first coordinate vanishes identically cannot occur.

Some $J$ rows from the homogeneous equations now determine $c$ uniquely. Indeed their full system is injective on the translation space of this product, since its kernel is the normal line and every translation vector has first coordinate zero. Rank is unchanged by extending the field. Choose the rows and expose them. If they do not give a valid normal over $\mathbb F_p$ in the given bin, the event is empty. Otherwise the remaining $r-J$ conditions cost at most $e^{-(r-J)\mu S}$ by independence, again testing the determinant equation last when applicable.

Including the choices of spaces, the coefficient of $S$ in the log probability bound apart from the errors is

~~~math
 \begin{aligned}
   \sum_i h_i(\mu-j_i)-(r-J)\mu
      &=-r+(a-1+B-r)(\mu-1)
                   -\sum_i(h_i-\mu)(j_i-1)
      \\ &\le -r .
 \end{aligned}
~~~

Here we start the bins at one, so $1\le\mu\le h_i$ for every block. The support, row choices, dimensions and bins together cost $O(k\ln(2n))$ in the logarithm, since at most $k$ rows are exposed and there are $O(1+kS)$ bins. This is absorbed by (2), and the summed errors are $O(rkS/((r-k+1)L))$. This proves (1) and the determinant bound.
