# An oblique cube on the rank increases of a relation lattice

## A grid inside a translate of the binary sums

Keep the prime, multiplier and two tests of the [common grid theorem](a-common-grid-in-the-differences-at-the-quadratic-width.md#all-the-small-fractions-on-one-step), with $m=d^2$. Write $`A_m`$ for the binary subset sums on the first $m$ powers, $r\le d$ for the degree of the lift and $H$ for its log Mahler measure.

**Theorem.** If $`0<H\le10^{-6}`$ and $d$ is sufficiently large, the single-copy conclusion of that theorem holds. Thus, for every integer $1\le R\le2^{\lfloor d^2/2\rfloor}$ there are a set $W$ containing zero and a single $`y\in A_m`$ with

~~~math
 \boxed{\begin{aligned}
       \ln|W|&\ge mH-r\ln R-O(r\ln(2d)),
       \\ y+\sum_{w\in W}\sum_{i=0}^{r-1} b_{w,i}x^i w&\in A_m
                      \quad\left(\sum_{w,i}|b_{w,i}|\le R\right).
 \end{aligned}}                                                       \tag{1}
~~~

The coefficients are arbitrary integers. In particular a translate of a proper grid of rank $r$ and log cardinality $mH-O(r\ln(2d))$ lies in the binary sums. The hypothesis on $H$ allows it to decrease arbitrarily slowly. The lower bound still depends on $H$.

The proof uses a covering radius strictly below $3/2$. The directions in the covering comparison are chosen at the sites where a projected lattice gains rank. They need not lie in the subspace used to count independent characters. This distinction lets a projected volume cancel a determinant in the count.

## A covering estimate

Let $Q$ be a monic integral polynomial of degree $k$ with unit constant term, and $`T_i`$ the lattice of integral multiples of $Q$ in coefficient width $i$. All determinants are covolumes and duals are taken in the respective spans. Use $`L=T_m`$ and $`E=\mathop{\mathrm{span}} L`$. Assume $`k<j<m`$ and

~~~math
 \begin{aligned}
     \det U&\ge e^{-\lambda h}
       &&\text{for every rank-}h\text{ sublattice }U\subseteq T_j^\vee,
     \\ \ln(\det T_{i+1}/\det T_i)&\le\lambda
       &&\text{for }j\le i\lt m .
 \end{aligned}                                                        \tag{2}
~~~

We claim that uniformly for $0\le\lambda\le10^{-5}$ and $j/m$ sufficiently small,

~~~math
                    E=L+(E\cap[-1.47,1.47]^m).                       \tag{3}
~~~

### The comparison on a cube with arbitrary directions

Let $f$ be a product probability density on $[-1,1]^m$, extended by zero, with even identical factors whose square roots are Lipschitz, positive in the interior and zero at the endpoints. Suppose the one-dimensional score has finite second moment $S^2$. Write

~~~math
                  V(u)=\int_{\mathbb R^m}|\partial_u f| .
~~~

For all unit vectors $V(u)\le S$ by independence and the zero mean of the scores. If covering with radius $T>0$ fails, there is a primitive rank-$`h`$ sublattice $\Gamma\subset L^\vee$, $h>0$, with the following property for **all** orthonormal systems $`u_1,\ldots,u_h`$ in $E$. Put $`F=\mathop{\mathrm{span}}\{u_i\}`$. When $`\mathop{\mathrm{proj}}_F\Gamma`$ has rank $h$,

~~~math
 \boxed{\displaystyle
          \frac{2T}{\mathrm e}\det(\mathop{\mathrm{proj}}_F\Gamma)^{1/h}
                    \le\frac1h\sum_{i=1}^h V(u_i).}                  \tag{4}
~~~

Here and below $\mathrm e$ denotes the base of natural logarithms.

We give the changes to the [tensorized rank comparison](a-binary-grid-at-slow-rates-by-tensoring-the-rank-comparison.md#repeating-the-comparison-at-a-single-minimizing-test), which uses [Letwin, Reis and Rothvoss, Sections 6–7 and Appendix B](https://hexagonmath.org/pdf/2612.01564v1#page=20). First use a finite list of fibers parallel to $E$, with amplitudes the square roots of their conditional densities, as in the [cube section argument](a-binary-grid-at-slow-rates-by-tensoring-the-rank-comparison.md#the-cube-section). For such a list replace $V$ by the average directional variation on its fibers. Suppose the Minkowski average dilated by $T$ fails to cover with $L$. Use the [fixed quotient](a-binary-grid-at-slow-rates-by-tensoring-the-rank-comparison.md#the-fixed-quotient) of the minimizing tests, writing $P$ for projection onto the span of its associated dual lattice $\Gamma$. This choice precedes the choice of directions.

Take the cube $`B=\sum_{i=1}^h[-u_i,u_i]`$ in $F$. In the comparison on $b$ copies take $B^b$ with the usual arbitrarily small Euclidean thickening. On the quotient the volume divided by the projected lattice determinant per copy is

~~~math
             \frac{\mathop{\mathrm{vol}}_h(PB)}{\det(PL)}
                          =2^h\det(\mathop{\mathrm{proj}}_F\Gamma).
~~~

Indeed the absolute Jacobian of $P$ on $F$ is the same as that of $`\mathop{\mathrm{proj}}_F`$ on $`\mathop{\mathrm{span}}\Gamma`$ by transposition. Also $(PL)^\vee=\Gamma$ by primitivity. The projected volume gives the count even for this oblique cube. For every projected lattice point in a dilate of $PB$, choose a preimage in the dilate of $B$, then move in the kernel to a lattice preimage. The displacement is bounded by the covering radius of the fixed kernel lattice. Thus any fixed positive relative thickness suffices in the large dilation limit.

Put $s=bh$. The lower estimate (6) of the tensorized comparison now reads

~~~math
        sT\,\frac{(s!)^{1/s}}{s+1}\,
                    2\det(\mathop{\mathrm{proj}}_F\Gamma)^{1/h}.
~~~

The upper estimate is $`b\sum_i V(u_i)`$ after letting the thickening tend to zero. Indeed the support function of the cube is the sum of absolute directional components, so the [directional variation estimate](two-copies-for-the-quadratic-grid-by-variation-in-the-covering-argument.md#from-translated-weights-to-the-loss) applies term by term. For each such direction the other factors of the product density integrate to one. Divide by $s$ and let $b$ tend to infinity. Stirling gives (4) for the finite list.

Finally sample the fibers from the marginal on $E^\perp$. Their mean parameter tends to zero, so failure of covering for $T$ on the central section implies failure for sufficiently long lists by compactness, as in the cube section argument. Their mean variations converge uniformly on unit directions in $E$ to $V$ by Fubini, the law of large numbers and finite nets, since the Lipschitz bound in the direction variable is the integral of the full fiber gradient norm, of finite mean. Taking $`F=\mathop{\mathrm{span}}\Gamma`$ bounds the determinants of the lattices selected along the lists. Finitely many primitive sublattices have bounded determinant by discreteness of exterior powers. Pass to a fixed one on a subsequence, proving (4).

### Selecting directions using rank increases

Suppose (3) fails. Take $T=1.47$ in (4). With $`F=\mathop{\mathrm{span}}\Gamma`$ the estimate gives

~~~math
                  \det\Gamma\le (\mathrm e S/(2T))^h .
~~~

Return to $`P=\mathop{\mathrm{proj}}_{\mathop{\mathrm{span}}\Gamma}`$. Choose an interval of $j$ sites with $`\sum\|Pe_i\|^2\le2hj/m`$ by averaging, where $`e_i`$ denotes a coordinate vector. Grow the interval to all sites by adjoining neighbors. Use the nested real relation spans within $E$ on the successive intervals. Their lattices are isometric copies of the $`T_i`$, since $Q(0)\ne0$.

Project $\Gamma$ onto each of these spans. Each projection is a lattice in the corresponding dual. Write $`h_0`$ for the rank of the first projection. We have

~~~math
                            h_0=o(h)\quad(j/m\to0) .                 \tag{5}
~~~

Indeed (2) implies the same dual determinant bound at all later widths. At each step project a dual sublattice to the preceding span. A nonzero kernel has rank one and generator of length at least $e^{-\lambda}$ by the quotient length bound in (2). Multiplication of determinants gives the assertion by induction. Consequently the kernel in $\Gamma$ of projection to the first span has determinant at least $`e^{-\lambda(h-h_0)}`$ and the projected lattice there has determinant at least $`e^{-\lambda h_0}`$. The product of these two determinants equals $\det\Gamma$ times the product of the $`h_0`$ nonzero singular values of projection from $`\mathop{\mathrm{span}}\Gamma`$ to that span. This follows by extending a basis of the primitive kernel to a basis of $\Gamma$. The sum of their squares is at most $2hj/m$. For $`h_0>0`$ we obtain

~~~math
        e^{-\lambda h}\le
        (\mathrm e S/(2T))^h(2hj/(m h_0))^{h_0/2},
~~~

giving (5) for fixed $S$.

Start $F$ with the span of the first projected lattice. At each step where the projected rank increases, adjoin to $F$ the unit vector $`z_i`$ perpendicular to the old relation span in the new one, positive at the newly added site $i$. The resulting system, starting with any orthonormal basis of the initial space, is orthonormal and has $h$ members. We have

~~~math
                   \det(\mathop{\mathrm{proj}}_F\Gamma)
                               \ge e^{-\lambda h}.                   \tag{6}
~~~

In fact, at each stage project the current lattice further onto the directions selected so far. At a step with unchanged rank this further projection is unchanged. At a rank increase it projects back onto the preceding further projection with kernel containing the new one-dimensional kernel and **equal** to it because the preceding further projection was injective on the preceding span of the projected lattice. This new kernel has determinant at least $e^{-\lambda}$ by (2). This also proves injectivity at each step by induction. The initial determinant bound in (2) now gives (6). Moreover

~~~math
                        \langle z_i,e_i\rangle\ge e^{-\lambda}
~~~

since the new integral quotient has a generator with entry one at the new site, by the unit endpoints. Its orthogonalization has the same entry and length at most $e^\lambda$.

This argument also works with any nested list of relation lattices in place of the intervals, ending at $L$. For each rank-$`h`$ projection it suffices to start with a lattice whose span has projection trace $o(h)$ uniformly and whose dual satisfies the lower bound in (2). Each extension must be primitive of rank increase one with quotient length at most $e^\lambda$ and have a perpendicular unit increment with some coordinate of modulus at least $e^{-\lambda}$. These are exactly the properties used in (5), (6) and the variation bound below.

### A density almost constant on the interval

Take $a=0.06$ and use the following one-dimensional density,

~~~math
          f_1(t)=\frac1{2-a}
          \begin{cases}
           1,& |t|\le1-a,
           \\ \cos^2\big(\pi(|t|-1+a)/(2a)\big),&1-a<|t|\le1,
           \\ 0,&|t|>1 .
          \end{cases}
~~~

Its variation is $2/(2-a)$ and its score has second moment $S^2=\pi^2/(a(2-a))$ by integration of four times the squared derivative of its square root. Decomposing $`z_i`$ into its coordinate component and the perpendicular remainder gives

~~~math
          V(z_i)\le \frac2{2-a}+S\sqrt{2\lambda}\lt1.073 .
~~~

The first $`h_0`$ directions cost at most $S$ each. By (4)–(6),

~~~math
              T\le\frac{\mathrm e}{2}e^\lambda(1.073+o(1))
                          \lt1.47
~~~

for sufficiently small $j/m$. This contradiction proves (3).

## An integer center and the passage to bits

Take $H\le10^{-6}$. Use the [short multiplier construction](a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices) for the first two alphabets there, now with $\lambda=10^{-5}$. Since $\lambda-H\ge9\cdot10^{-6}$, the same construction works with larger absolute constants. It gives (2) at $j\ll r\ln(2r)/H=o(m)$ by $H^{-1}\ll\ln^3(2r)$ and $r\le d$. Write $V$ for the matrix of the $m$ power columns modulo $Q$, and put $\mu=V\mathbf 1/2$.

We need an integer center $`y_Q`$ whose translate of a small zonotope lies in the binary readings. We first show

~~~math
         \mathbb R^k=\mathbb Z^k+V[-0.015,0.015]^m .                 \tag{7}
~~~

Indeed write $\Pi$ for projection onto $E^\perp$. Each $`\|\Pi e_i\|^2\le2\lambda`$ by the [endpoint leverage argument](a-central-ellipsoid-of-binary-differences-by-opposite-fourier-slices.md#the-sum-of-the-section-maxima). As in the [small fundamental cell proof](the-doubling-cost-at-all-later-widths-and-alphabets.md#filling-the-inner-digit-box-for-five-or-more-copies), the lattice $\Pi\mathbb Z^m$ has dual $E^\perp\cap\mathbb Z^m$ with every rank-$`s`$ determinant at least $(2\lambda)^{-s/2}$. Indeed any integral basis matrix has a nonzero maximal minor, and on orthonormalizing the rows the corresponding absolute minor is at most $(2\lambda)^{s/2}$ by Hadamard. The central section bound from that proof gives covering radius at most $`\pi\sqrt{2\lambda}<0.015`$ in ambient sup norm. Applying $V$ proves (7).

Choose $`y_Q`$ by (7) applied to $\mu$. Every integral point of

~~~math
                     y_Q+V[-0.01,0.01]^m
~~~

has a real preimage within $0.025$ of $\mathbf 1/2$ in sup norm. It has an integral preimage as the first $k$ columns are a basis. Their difference belongs to $E$. Subtract a relation from the integral preimage using (3). Each resulting integer is within $`1.47+0.025<1.5`$ of $1/2$, hence zero or one. This includes the center itself.

Now apply the [construction of all steps](a-common-grid-in-the-differences-at-the-quadratic-width.md#constructing-all-steps-and-all-their-combinations) with $\epsilon=0.01$ and the single translate $`y_Q`$. Its bound (9), the reduction and the properness argument are unchanged. This gives (1).
