# A degree-56 measure bound from weighted confluent rows

Every nontorsion algebraic unit for which some positive power has degree at most 56 satisfies

~~~math
                            M(\alpha)>\frac{2121}{2000}=1.0605 .
~~~

This improves the degree-56 constant from $1.05721$. The proof rescales the rows of one determinant while preserving its value. This reduces the volume contributions of the conjugates on the unit circle and gives a simultaneous improvement at the expanding conjugates. [Previous degree-56 bound and descent to stable degree](a-degree-56-measure-bound-from-the-radii-of-all-expanding-conjugates.md) · [Arb verifier](verify_degree_56_weighted_rows.py)

## The row weights

By the class-product descent, low-degree census and nonreciprocal bound, it suffices to treat reciprocal units of stable degree $d=56$. Keep the previous powers $j=(1,5,7,11,13,17,19)$ and multiplicities $m_j=(19,2,3,4,3,2,1)$. Put $T=\sum m_j$, $N=dT$, $U=\sum jm_j$, $H=\ln M(\alpha)$ and $h=\ln(2121/2000)$. For the row indices $0\le l<N$ set

~~~math
 y_l=\frac{2l+1-N}{N},\qquad
 u_l=-5y_l^2-5y_l^8-20y_l^{32},\qquad
 w_l=\exp\left(u_l-\frac1N\sum_{a=0}^{N-1}u_a\right).
~~~

Multiply row $l$ by $\sqrt{w_l}$. Because the log weights sum to zero, the confluent determinant and its arithmetic lower bound stay the same. The weights also satisfy $w_l=w_{N-1-l}$. Let $\ell_m$ and $\ell_m^w$ be the unweighted and weighted log squared volumes of the $m$ derivative columns at one. Each is a finite Gram determinant. Put $C=2NU$ and

~~~math
                      E=\frac{d}{C}\sum_j(\ell_{m_j}-\ell_{m_j}^w).
~~~

For a reciprocal pair of nodes of common angle and opposite log radii $\pm v$, let $D_m^w(v)$ be the combined weighted squared volume and put

~~~math
       g_m^w(v)=2mNv+2\ell_m^w-\ln D_m^w(v),\qquad
       L_m^w(v)=\ln D_m^w(v)-2m^2\ln(2\sinh v).
~~~

As before, $e^{L_m^w(v)}$ is a sum of positive multiples of $e^{av}$ with $|a|\le2m(N-2m)$. In the squared-minor expansion each previous coefficient is multiplied by a product of positive row weights. Thus $L_m^w$ is convex, $L_m^w(0)=\ell_{2m}^w$, and $2mNv-L_m^w(v)$ is increasing. One can also use

~~~math
 g_m^w(v)\ge 2m^2 v+
 2\max\bigl(0,\ell_m^w-m\ln(\max_l w_l)+m^2\ln(1-e^{-2v})\bigr).
~~~

Indeed symmetry preserves the earlier reflection identity between the inner and outer squared volumes. In the upper bound for the inner volume, $m$ chosen row weights contribute at most $(\max_l w_l)^m$ to each squared minor. The inner volume is also at most its value at one since its expansion uses nonnegative powers of the radius. [Unweighted radial bound and Schur argument](a-degree-56-measure-bound-from-the-radii-of-all-expanding-conjugates.md#a-bound-at-one-pair-of-nodes)

## Two or more expanding roots

Let $t_1,\ldots,t_k$ be the positive log radii and $f(t)=\sum_j g_{m_j}^w(jt)$. Group the two nodes from each expanding root with its reciprocal of the same angle. The remaining nodes have modulus one. Hadamard's inequality for column groups now gives

~~~math
                     H\ge B(\delta)+E+\frac1C\sum_{i=1}^k f(t_i).
~~~

Here $B(\delta)$ is the previous unweighted confluent lower bound and $\delta$ is the same unconditional trace-field log root discriminant bound. The additional term $E$ replaces the unweighted grid volumes by the weighted volumes before the paired gains are taken. [Discriminant formula and scalar test](a-degree-56-measure-bound-from-the-radii-of-all-expanding-conjugates.md#a-scalar-inequality-simultaneously-covering-all-radii)

Suppose $H\le h$. Partition $[0,h]$ into $K=1024$ equal cells. At every power use chords of $L_m^w$ at the fractions $0,1/32,1/16,1/8,1/4,1/2,1$ of $jh$. For a cell with scaled endpoints $u=jih/K$, $v=j(i+1)h/K$, subtract the chord at $u$ from $2mNu+2\ell_m^w$, then subtract $2m^2\ln(2\sinh v)$. The monotonicity above makes this a lower bound for the angular gain throughout the cell. Take the maximum with the radial bound at $u$ and sum over $j$ to obtain a lower bound $s_i$ for $f$ there.

For $2\le k\le4$ take $b=1/25$, and for $5\le k\le28$ take $b=0$. For every compatible number of nonreal trace pairs and every cell the verifier checks

~~~math
       B(\delta)+E+bh+k\left(\frac{s_i}{C}-\frac{b(i+1)h}{K}\right)>h .
~~~

The exponential of the smallest left side exceeds $1.06057$. Since $\sum t_i=H$ and $b<1$, this contradicts $H\le h$.

## One expanding root

A sole expanding root is real. Its powers in the profile are all odd, so the expanding and contracting nodes for all these powers have the same angle. Group the two nodes at $j=1$ together. Put all twelve nodes for $j=5,7,11,13,17,19$ in a second group, keeping every multiplicity. Let $D(H)$ be the product of the two weighted squared volumes. It is increasing for $H>0$.

To see this for either group, remove the common angle and write its nodes as $e^{aH}$ for a symmetric set of signed slopes $a$, with equal multiplicities $m_{-a}=m_a$. In a confluent row minor the cross differences factor out with powers $m_am_b$. The product of their absolute values is

~~~math
            \prod_{a\lt b}\left(2\sinh\frac{(b-a)H}{2}\right)^{m_am_b}.
~~~

Indeed the omitted exponential factors cancel under $a\mapsto-a$. The remaining Schur polynomial is symmetric in its variables and has nonnegative coefficients. The multiset of variables is preserved by $H\mapsto-H$. Its value is thus a nonnegative sum of constants and hyperbolic cosines, increasing in the weak sense on $H\ge0$. The same monotonicity holds upon squaring each minor and adding it with its positive product of row weights.

Consequently $D(H)\le D(h)$. The other $d-2$ nodes per power have modulus one. Comparing the unchanged arithmetic lower bound with this upper bound would require

~~~math
    h\ge h+B(\delta)+
       \frac{d\sum_j\ell_{m_j}-(d-2)\sum_j\ell_{m_j}^w-\ln D(h)}{C}.
~~~

The terms $h$ cancel. The exponential of the right side exceeds $1.06069$, which contradicts the display. The joint Gram entries are single finite sums of $w_l\binom li\binom lj e^{(a+b)lh}$. The column factors omitted from the entries cancel within each symmetric set of slopes. [Exact weighted Gram matrices and all numerical inequalities](verify_degree_56_weighted_rows.py)
