# Keeping both ends in the Fourier rounding estimate

Let $\beta$ be a nontorsion algebraic unit of degree $d$ with $H=\ln M(\beta)\le 1/1000$. Suppose $\gamma=\beta^2$ still has degree $d$, with minimal polynomial $`P_2`$. Let $P$ be the minimal polynomial of $\beta$. In the power basis of $O=\mathbb Z[\beta]$, put

~~~math
 Z_m=\mathop{\mathrm{vol}}_d\left(\sum_{0\le i\lt m}[0,1]\beta^i\right),
 \qquad
 S_m=\ln\left|\sum_{0\le i\lt m}\{0,\beta^i\}\right|.
~~~

The following version of the [Fourier rounding estimate](averaging-the-position-of-the-rounding-error-in-a-binary-word.md) has no restriction on the number of roots off the unit circle. We keep every power at both ends of the word. All constants are absolute.

**Theorem.** There are constants $`C_0,C`$ such that for $`\ln m\ge C_0\sqrt d\ln(2d)`$,

~~~math
 \begin{aligned}
 -d\ln 2&\le\ln Z_m-S_m\le Cd+4\left(
      \tfrac12(d\ln d-\ln|\mathop{\mathrm{disc}}P_2|)
      +Cd\big(\ln\ln(3d)+H\ln(2d)\big)-\ln m
                                  \right)_+ .
 \end{aligned} \tag{1}
~~~

Here $`x_+=\max(0,x)`$. In particular the error is $O(d)$ for $\ln m\ge(1/2+\epsilon)d\ln d$ when $d$ is sufficiently large and $H$ sufficiently small in terms of $\epsilon>0$. One may replace $`|\mathop{\mathrm{disc}}P_2|`$ by the smaller $`|\mathop{\mathrm{disc}}P|`$ since their ratio is $[O:\mathbb Z[\gamma]]^2$.

There are four boundary errors. We retain the coefficient four in (1) when the positive part is large. A more precise estimate uses only the short volume at $\gamma$. Write $`Z_t(\gamma)`$ in the power basis of $\mathbb Z[\gamma]$. For $t=\lceil A d\ln(2d)\rceil$ and a suitable fixed absolute $A$ we prove

~~~math
 \ln Z_m-S_m\le Cd+4\left(
   \ln Z_t(\gamma)+C(d+tH)-\ln m
                         \right)_+.                                  \tag{2}
~~~

For example, if $`P_2`$ is reciprocal, the expression inside the positive part in (1) may be reduced by

~~~math
               \frac12\sum_{P_2(z)=0,\ |z|\ne1}
                      \left(\ln\frac1{t\,|\ln|z||}\right)_+.         \tag{3}
~~~

## Two gaps and four retained pieces

The [zonotope volume formula](the-radial-contribution-and-the-largest-folded-minor.md#statements) writes $`Z_m`$ as the sum of absolute $d$-column minors of the power matrix. Split the middle half of the sites into $4d$ disjoint intervals of lengths differing by at most one. The total weight of minors meeting a particular interval, summed over these intervals, is at most $`d Z_m`$. Fix one interval $I$ for which the weight is at most $`Z_m/4`$.

Choose four independently varying even endpoints $`a<b<c<f`$ inside $I$. We may take each from a list of $l\gg m/d^2$ choices, spaced at least $4d$ apart within each list, with the four lists in successive subintervals separated by gaps of length $\gg m/d$. For instance, use the even-numbered ninths of $I$, numbering from one. Make free the even positions in $[a,b)$ and the odd positions in $[c,f)$. The four remaining progressions are

~~~math
 \begin{array}{ll}
   A_1=\{i\text{ even}:0\le i\lt a\},&
   A_2=\{i\text{ even}:b\le i\lt m\},
   \\ A_3=\{i\text{ odd}:0\le i\lt c\},&
   A_4=\{i\text{ odd}:f\le i\lt m\}.
 \end{array}
~~~

Write $`K_h=\sum_{i\in A_h}[-1,1]\beta^i`$. The volume on the retained positions with coefficient intervals of length one is at least $`3Z_m/4`$, since every minor missing $I$ survives.

## Splitting a target over the two integral lattices

Write $`O_0=\mathbb Z[\gamma]`$ and $`O_1=\beta O_0`$, both full lattices with $`O_0+O_1=O`$. Give each progression the corresponding lattice $`L_h`$ according to its parity. The joint real space is $O\otimes\mathbb R$. We need at least $`B=e^{-C_1d}Z_m`$ distinct targets $x\in O$, each with a splitting

~~~math
      x=\sum_{h=1}^4 x_h,\qquad x_h\in L_h,\qquad
      x_h-\tfrac12\sum_{i\in A_h}\beta^i\in K_h/64.                  \tag{4}
~~~

Take as candidates all order points obtained by adding $`\sum_h K_h/256`$ to the sum of the four midpoints. To count these and split them we give a common cell construction.

On any interval of $L$ consecutive powers of a fixed nonzero element of degree $d$, a linear functional on these powers has value at any middle-third site of magnitude at most $\sqrt{5d/L}$ times its two-norm on the interval, for $L$ large. Indeed on blocks of length $\lfloor L/4\rfloor$ the space of rows of values of real linear functionals is the same in local coordinates, by invertibility of multiplication. The orthogonal projection onto that space has trace at most $d$. Place the site at a position with the smallest diagonal entry of that projection. The same bound holds with the one-norm on the right. By support functions this puts each such middle column in $\sqrt{5d/L}$ times the centered zonotope on that interval with coefficient bounds one.

An interval of length $\gg m$ before $I$ retains both parities. Choose a fundamental parallelepiped centered at zero on $d$ consecutive middle powers there. They are an integral basis of $O$ since $\beta$ is a unit. The preceding bound puts this cell inside $`\sum_h K_h/512`$ for $`C_0`$ large. Cover the body using $`\sum_h K_h/512`$ around the sum of the midpoints by translates of the cell by order points. The centers of all cells meeting this body are candidates. Each cell has volume one, so the volume lower bound on the retained positions gives at least $B$ candidates for an absolute $`C_1`$.

Next consider the path of pieces in the order $1,3,2,4$. For each edge there is an interval of length $\gg m/d$ where both endpoint pieces occur on their respective parities. In particular pieces 3 and 2 overlap between $b$ and $c$. Each edge admits a sublattice of the intersection of the two lattices with a centered fundamental cell inside **both** corresponding bodies $`K_h/1024`$. To see this write

~~~math
          P(X)=P_{\rm ev}(X^2)+X P_{\rm od}(X^2),
          \qquad g=P_{\rm od}(\gamma).
~~~

We have $g\ne0$, since $\gamma$ has degree $d$, and $`P_{\rm od}`$ cannot vanish identically under the degree assumption. Moreover $`\beta g=-P_{\rm ev}(\gamma)`$. For $k$ in the middle of the overlap take the $d$ independent vectors $g\beta^{k+i}$ for $`0\le i<d`$. For either parity use the expression involving $g$ or $\beta g$ as appropriate, shifting the exponent down by one in the latter case. Thus each vector is an integral combination of middle powers of **either** parity with coefficient one-norm at most $`\|P\|_1\le\exp(C_3\sqrt d\ln(2d))`$. Indeed for $`|z|=1`$ append $`l_0=\lceil\sqrt d\rceil`$ divided-derivative rows at $z$ to the conjugate rows of $P$, using the first $`d+l_0`$ powers. Their absolute confluent Vandermonde determinant is $`|P(z)|^{l_0}|\mathop{\mathrm{disc}}P|^{1/2}`$. Each divided derivative row of order $j$ has norm at most $`(d+l_0)^{j+1/2}`$, and the original rows have product of norms at most $`(d+l_0)^{d/2}e^{(d+l_0-1)H}`$. Hadamard and the coefficient integral on the circle give the bound, as in the [rank estimate (6)](a-uniform-width-for-the-rank-of-the-binary-relations.md#a-smaller-width-for-rank). The middle-column bound on the two progressions now proves the cell claim since $`d\|P\|_1 O(d/\sqrt m)\le 1/1024`$ for $`C_0`$ sufficiently large.

For any candidate fix its four real pieces in the indicated midpoint translates of $`K_h/256`$. Start with any splitting over the four integral lattices, possible since $`O_0+O_1=O`$. Along the path from piece 1 to piece 4, correct the current integral piece toward its prescribed real piece by a vector of the edge sublattice, subtracting that same vector from the next integral piece. The error can be put in the common cell. Pass this remaining error with opposite sign to the next **real** piece, so the remaining totals still agree. Each piece is affected by at most two such cell errors and the final piece requires no further correction. Since $`1/256+2/1024<1/64`$, this proves (4). In particular no index of either parity lattice has been charged to the target count.

## One error per boundary

Fix one splitting for each target. Round pieces 1 and 3 in increasing order and pieces 2 and 4 in decreasing order. This rounds each progression **toward** its own boundary with the free sites. Up to multiplication by its initial power the list is a progression of $\gamma$ or $\gamma^{-1}$, both units of log measure $2H$.

For either direction there is a real relation on the first $t$ sites with first coordinate one and squared tail norm at most $1/100$. Indeed the [endpoint Gram estimate](a-uniform-width-for-the-rank-of-the-binary-relations.md#removing-one-residue-class-without-losing-the-exponential-rate) bounds the log of the minimum Euclidean norm by

~~~math
                  \frac{2tH+(d/2)\ln t}{t-d}.
~~~

For sufficiently large fixed $A$ this is at most $\tfrac12\ln(1.01)$. Form a unit lower triangular matrix with all fitting translates as its initial columns and coordinate vectors as the last $t-1$ columns. Apply the [triangular rounding theorem (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) to twice the centered input coefficients in (4). The inputs are at most $1/32$ in magnitude and the squared column tails are below $67/3200$. On returning from signs to bits, the rounded value $`y_h`$ satisfies

~~~math
          w_h=x_h-y_h\in L_h\cap
                    \sum_{i\in D_h}[-25,25]\beta^i ,                 \tag{5}
~~~

where $`D_h`$ consists of the last $t$ processed sites. In fact the inverse image of the sign error has coefficients of magnitude at most 50, and all the relation columns have zero reading.

Multiplying by the inverse of the smallest power in $`D_h`$ sends $`L_h`$ to $`O_0`$, and the interval of powers to the first $t$ powers of $\gamma$. Adjoin disjoint half-open cells on the first $d$ powers. The number of possible values in (5) is at most

~~~math
                         E=51^d Z_t(\gamma).                           \tag{6}
~~~

Let $`J_h`$ denote the nearest $d$ free sites on the same parity across this boundary. Every $`w_h`$ in (5) is an integer combination of the readings on $`J_h`$ with coefficient one-norm at most $\exp(O(d+tH))$. Here are details. In the local coordinates of (6), choose any integral representation on the first $d$ sites. Its difference from the bounded real representation in (5) vanishes at all conjugates, hence is a real multiple of $`P_2`$. Round the multiplier coefficients to the nearest integers and subtract the resulting integral multiple from the integral representation. This gives an integral representation on $`D_h`$ with coefficient magnitudes at most $`25+\|P_2\|_1\le25+2^d e^{2H}`$.

To move this to $`J_h`$, order $`J_h`$ from the farthest site toward the boundary. Relative to its first power, the last powers in $`D_h`$ have exponents at most $d+t$ in the corresponding direction $\lambda=\gamma^{\pm1}$. In the power basis of $\lambda$ the generating series of its powers has denominator $`\prod_\sigma(1-\sigma(\lambda)X)`$ and numerator of degree less than $d$, by the recurrence. The numerator has total coefficient one-norm at most $d2^d e^{2H}$ by multiplying the first $d$ terms by the denominator. We give the coefficient bound for its reciprocal.

Write $`z_i`$ for the conjugates of $\lambda$ and fold to $`v_i=z_i/\max(1,|z_i|)^2`$. With $r=e^{-1/t}$, the [smoothed discriminant estimate](a-uniform-width-for-the-rank-of-the-binary-relations.md#choosing-many-strides) gives

~~~math
       \sum_{k\ge1}\frac{r^k}k\left|\sum_i v_i^k\right|^2
        \le d\ln\frac1{1-r}+4(d-1)H+\frac{d(d-1)}{2t}\ll d\ln(2d).
~~~

Indeed expand into $`-\sum_{i,j}\ln|1-r v_i\bar v_j|`$. Off the diagonal use $`|1-rv_i\bar v_j|\ge\sqrt r\,|1-v_i\bar v_j|`$ and
$`|1-v_i\bar v_j|\ge |z_i-z_j|/(\max(1,|z_i|)\max(1,|z_j|))`$, then the nonzero integral discriminant.

On $`|X|=r e^{-2H}`$ the contribution to the log absolute reciprocal denominator from the folded power sums is at most $O(\sqrt d\ln(2d))$ by Cauchy–Schwarz with $\sum r^k/k$. Replacing these power sums by the original ones changes it by at most

~~~math
       \sum_{k\ge1}\frac{|X|^k}k
                   \sum_{|z_i|>1}2k\ln |z_i|\,e^{2kH}
                \le 4H\sum_{k\ge1}r^k\le 4Ht .
~~~

The expansion converges since every conjugate has modulus at most $e^{2H}$. Cauchy's coefficient estimate through degree $d+t$ now gives $\exp(O(\sqrt d\ln(2d)+tH))$, proving the claimed bound after multiplication by the numerator and the coefficients on $`D_h`$.

For an additive character $e(\theta(\cdot))$ on $O$ write $e(u)=\exp(2\pi\mathrm i u)$, and let $`\|u\|`$ be distance to the nearest integer. With $`s_h`$ the endpoint varying in the $`h`$th list, define

~~~math
     p_h(s_h)=\sum_{i\in J_h}\|\theta(\beta^i)\|^2,\qquad
     L=\exp(C_2(d+tH)).
~~~

The coefficient bound implies uniformly for the errors in (5)

~~~math
                 |e(-\theta(w_h))-1|^2\le L p_h(s_h).                \tag{7}
~~~

## Averaging independent boundaries

Write $s=(a,b,c,f)$, and let $`X_s`$ be the law of the sum of independent fair bits on the free sites. We use the Fourier transform with positive sign on $O$. For any subset $`U\subseteq\{1,2,3,4\}`$, fixing the endpoints outside $U$, one has

~~~math
       \sum_{s_U}|\widehat X_s(\theta)|^2
                    \prod_{h\in U}p_h(s_h)\le 1 .                   \tag{8}
~~~

Indeed order the lists for $a,c$ from largest to smallest, and those for $b,f$ from smallest to largest. At each endpoint the current free interval on that parity contains the sites $`J_h`$ of this choice and of **all preceding choices**. All these $d$-site blocks are disjoint, also between the two ends of either gap. The squared cosine formula and $`\cos^2(\pi u)\le e^{-4\|u\|^2}`$ bound $`|\widehat X_s|^2`$ by the product over $h\in U$ of

~~~math
                 \exp\left(-4\sum_{v\preceq s_h}p_h(v)\right).
~~~

The sum in (8) now factors. Each one-dimensional factor is at most $`\int_0^\infty e^{-4x}\,dx`$ by the right endpoint sum on the consecutive intervals of lengths $`p_h(v)`$.

Let $`T_s`$ be the uniform distribution on the distinct targets chosen at $s$. For each such $x$ choose one rounded value for each piece, so the total binary reading is $`x-\sum_h w_h(x)`$. Let $`Y_s`$ denote its law. The probability $`\mu=\mathbb E_s X_s*Y_s`$ is supported on the original binary sums, with the four endpoints sampled independently and uniformly. Expand the Fourier phase at each target by

~~~math
             e\left(-\theta\left(\sum_h w_h\right)\right)
                  =\prod_h\left(1+(e(-\theta(w_h))-1)\right).
~~~

For a fixed subset $U$ of $r$ factors where the difference is taken, let $`T_{s,w_U}`$ be the subprobabilities obtained by partitioning the targets according to the errors at those factors alone. The corresponding term in $\widehat\mu$ is

~~~math
        \mathbb E_s\sum_{w_U}\widehat X_s\widehat T_{s,w_U}
                   \prod_{h\in U}(e(-\theta(w_h))-1).
~~~

Fix the other endpoints. Cauchy–Schwarz over the $l^r$ active choices and their error tuples bounds the squared magnitude of this conditional average by

~~~math
         l^{-2r}(EL)^r\sum_{s_U,w_U}|\widehat T_{s,w_U}|^2 .         \tag{9}
~~~

For the first factor use (6) and (7), then apply (8). For the second factor integrate over the dual torus with Haar probability. By Parseval, $`\sum_{w_U}\|T_{s,w_U}\|_2^2=\|T_s\|_2^2\le 1/B`$ since the partition is disjoint. Hence the integrated bound is $(EL/l)^r/B$, also for the empty subset. Averaging over the other endpoints preserves it by Jensen. Summing the sixteen terms by the triangle inequality in $L^2$ yields

~~~math
                 e^{-S_m}\le \|\mu\|_2^2
                     \le B^{-1}(1+\sqrt{EL/l})^8.                   \tag{10}
~~~

Using $\ln l\ge\ln m-O(\ln(2d))$ and $`B=e^{-C_1d}Z_m`$ gives (2).

## The discriminant bound

For the $d$ by $t$ matrix $V$ of powers of $\gamma$ in the basis of $`O_0`$, the matrix $D$ of conjugate readings is the initial square Vandermonde matrix times $V$. Cauchy–Schwarz on the maximal minors and Cauchy–Binet give

~~~math
       Z_t(\gamma)^2\le\binom td\det(VV^{\mathsf T})
          =\binom td\frac{\det(DD^*)}{|\mathop{\mathrm{disc}}P_2|}
          \le \binom td\frac{t^d e^{4(t-1)H}}{|\mathop{\mathrm{disc}}P_2|}.
~~~

The last step is Hadamard on the rows. For reciprocal $`P_2`$ one can multiply the last expression by $`\prod_{|z|\ne1}\min(1,t|\ln|z||)`$ over its off-circle roots. Indeed scale each expanding row with $`u=\ln|z|`$ by $e^{-(t-1)u}$ and subtract the row at $1/\bar z$. The new entries have magnitude at most $\min(1,tu)$, and the square in the Gram determinant accounts for both roots, as in the [paired-row estimate (6)](a-strict-lower-bound-at-each-even-cutoff-of-the-binary-partition.md#a-determinant-at-a-separate-length). These bounds give (1) and (3) from (2) since $\ln(t/d)=O(\ln\ln(3d))$. The opposite inequality in (1) follows by adjoining the initial unit cell to each distinct binary sum and using containment in twice the full zonotope.

## Removing the degree condition

**Corollary.** For each $\epsilon>0$ there exists $\eta(\epsilon)>0$ such that for every nontorsion algebraic unit $\beta$ of degree $d$, without any condition on its powers,

~~~math
        H\le\eta(\epsilon),\qquad
        \ln m\ge(1/2+\epsilon)d\ln d
        \quad\Longrightarrow\quad
                       |S_m-\ln Z_m|\le C' d                         \tag{11}
~~~

with an absolute $C'$.

Square repeatedly as long as the degree drops. Each drop halves the degree, since a square root has relative degree at most two. In this case the log measure stays unchanged since each squared conjugate occurs twice. We reach $\alpha=\beta^a$ for a power of two $a\le d$ with degree $D=d/a$, log measure $H$, and $\alpha^2$ still of degree $D$. The degree $D$ can be required to exceed any fixed cutoff by decreasing $\eta(\epsilon)$, since bounded degree and bounded measure yield only finitely many minimal polynomials and nontorsion units have positive log measure.

For $`0\le j<a`$ let $`m_j`$ be the number of sites in the class $j$ modulo $a$. The products $\beta^j\alpha^i$ for $`0\le i<D`$ and $`0\le j<a`$ are exactly the original power basis in a different order. Thus the binary choices and the segment sums both split as Cartesian products in these coordinates, giving exactly

~~~math
          S_m(\beta)-\ln Z_m(\beta)
                =\sum_{j=0}^{a-1}\big(S_{m_j}(\alpha)
                                          -\ln Z_{m_j}(\alpha)\big).
~~~

Each $`\ln m_j\ge\ln m-\ln(2a)\ge (1/2+\epsilon/2)D\ln D`$ for sufficiently large $D$ in terms of $\epsilon$, uniformly in $a$. Apply (1) to $\alpha$ at each length. Its positive part vanishes by $`|\mathop{\mathrm{disc}}P_{\alpha^2}|\ge1`$ once $D$ is large enough and $H$ sufficiently small in terms of $\epsilon$. The sum of the remaining absolute errors is $O(aD)=O(d)$, proving (11).
