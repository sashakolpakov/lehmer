# The sparse pressure from a growing list of conjugates

For a nontorsion algebraic unit $\alpha$ put $H=\ln M(\alpha)$. On the character torus of $\mathbb Z[\alpha]$ let $y_j$ be the angle in radians of a character at $\alpha^j$. With Haar probability put

~~~math
     P_\alpha(t)=\lim_{n\to\infty}\frac1n\ln
          \int\exp\left(t\sum_{j=0}^{n-1}\cos y_j\right),\qquad t\ge0 .
~~~

We take the width limit at each fixed unit. We use natural logarithms. For sufficiently small $H$ set

~~~math
       Y=\ln(1/H),\qquad
       R=\left\lfloor\frac{\ln Y}{100\ln\ln Y}\right\rfloor .
~~~

Count the expanding conjugates individually, including both members of a complex pair. For an expanding conjugate $z$ call $\ln|z|$ its contribution. These contributions sum to $H$.

**Theorem.** Let $G$ be the sum of the $R$ largest contributions, or all of them if there are fewer. For arbitrary nontorsion algebraic units, as $H\to0$,

~~~math
       \boxed{\displaystyle
          P_\alpha(G)=o(H),\qquad
          P_\alpha(\lambda H)\le(\lambda H-G)_++o(H)
                              \quad(\lambda\ge0).}                     \tag{1}
~~~

The error in the second inequality is uniform in $\lambda$. The result also holds counting absolute log moduli of the contracting conjugates, by inversion and reversal of the word.

In particular, if $G/H\to1$ then $`P_\alpha(\lambda H)/H\to(\lambda-1)_+`$ locally uniformly. For $Z_n(z)$ the sum of $`z^{|\mathrm{supp}\,w|}`$ over signed words $`w\in\{0,\pm1\}^n`$ with $\sum_{j\lt n}w_j\alpha^j=0$, we then have at every width

~~~math
            0\le\frac{\ln Z_n(\lambda H/2)}{nH}
                             \le(\lambda-1)_++o(1)
~~~

uniformly on bounded $\lambda$ intervals. These consequences follow from the [pressure bounds by Fourier inversion and binary collisions](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#pressure-and-coefficients). We use throughout that pressure is nonnegative, increasing and 1-Lipschitz, by the [boundary argument](a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#monotonicity-of-the-local-expectations).

The [earlier argument for a bounded list](../2026-12-13/what-the-largest-expanding-conjugates-force-in-one-cosine-tail.md) used compactness twice, first to choose a power and then to control an exponential determinant. We quantify both steps. The proof permits arbitrarily small separations between distinct conjugates. It also allows distinct conjugates to coincide after taking powers.

## Selecting the list

Work on a subsequence with $G/H\to\rho$. When $\rho=0$ the bound $P_\alpha(G)\le G$ suffices, so assume $\rho>0$. Denote the selected list by $\mathcal S$ and its total contribution by $G_0$. Among the largest contributions, order ties to keep conjugate pairs together and discard a final unpaired member at the cutoff if needed. Its contribution is at most $H/R$ if the cutoff splits a pair. Also remove all contributions below $H/R^2$, losing at most another $H/R$.

Thus $G_0/H\to\rho$, the list is closed under complex conjugation, and its size $s$ and contributions satisfy

~~~math
          1\le s\le R,\qquad \ln|z|\ge H/R^2\quad(z\in\mathcal S).
~~~

For a positive integer $q$ the map taking conjugates to their powers of exponent $q$ has fibers of size $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$ by counting embeddings. Since each fiber meeting $\mathcal S$ consists of expanding conjugates of equal modulus, $e\le R^2$. Write $G_q$ for the sum of the contributions in the union of all fibers meeting $\mathcal S$. We have $G_0\le G_q\le H$. This enlargement will handle any loss of degree.

## A power with controlled arguments

Write $\vartheta\in\mathbb R^s$ for the arguments of $\mathcal S$ divided by $2\pi$. We find a positive integer $q$ with $qH\to0$ so that for $\beta=\alpha^q$ the distinct selected images can be written as

~~~math
      \beta_i=\exp(h z_i),\qquad
      h=qG_q/e,\qquad 1\le r\le s,\qquad 1\le i\le r .
~~~

We require a list of distinct nodes $z_i$ closed under conjugation, with

~~~math
 \begin{gathered}
   \sum_i\Re z_i=1,\qquad \Re z_i\ge R^{-2},\qquad |z_i|\le M,\quad M\ge2,
   \\ L=R^3,\qquad W=L+\ln M,\qquad
                R^{17}W=o(\ln(1/h)).                                 \tag{2}
 \end{gathered}
~~~

Consider the full lattice of vectors $(jH,j\vartheta+p)$ with $j\in\mathbb Z$, $p\in\mathbb Z^s$, in dimension $d=s+1$. Let $\mu_i$ be the least radius of a Euclidean ball centered at zero containing $i$ linearly independent lattice vectors. Put $E_i=\max(0,\ln(1/\mu_i))$ and $E_{d+1}=0$. We have $E_1\ge Y/d-O(\ln d)$. Indeed let $K=\lfloor e^{Y/d}\rfloor$ and partition the unit cube of the angle coordinates into $K^s$ equal cubes. Two of the $K^s+1$ multiples from zero through $K^s$ agree in a cube modulo one. Their difference gives a nonzero vector with first coordinate of magnitude at most $K^sH\le e^{-Y/d}$ and other coordinates of magnitude at most $1/K$.

For some $1\le j\le d$ we have

~~~math
                        E_j\ge R^{25}(1+E_{j+1}).                    \tag{3}
~~~

Otherwise iteration gives $E_1\le 2R^{25d}$, contradicting the lower bound since $25d\ln R\le(1/4+o(1))\ln Y$.

Let $U$ be the span of $j$ independent lattice vectors of norm at most $\mu_j$. Write $c$ for the norm of the projection of the first coordinate vector onto $U$ and put $a=\exp(-E_{j+1})$. Vectors in the lattice outside $U$ have norm at least $a$ by (3) and the definition of $\mu_{j+1}$. If $j=d$ there are none. The lattice points in $[-1,1]^d$ lie in at most $N=(C\sqrt d/a)^d$ translates of $U$. Indeed representatives of distinct translates have pairwise distance at least $a$, so partition the cube into cells of diameter less than $a$.

The first coordinates within any such translate span an interval of length at most $`2\sqrt d\,c`$. Together they cover all multiples of $H$ in $[0,1]$ since we can reduce the angle coordinates modulo one. Counting these multiples gives $`1\le N(2\sqrt d\,c+H)`$. Now $\ln N=O(d(\ln d+E_{j+1}))=o(Y)$ by (3), since $\mu_j\ge H$ and $d\le R+1$. Consequently

~~~math
             c>0,\qquad \ln(1/c)\ll d(\ln d+E_{j+1}).
~~~

In $U$ take a vector with first coordinate $b=\sqrt{\mu_j}$ and norm $b/c$, by rescaling the projection just used. Round its coefficients in the chosen basis of short lattice vectors to the nearest integers. The error in norm is at most $d\mu_j=o(b)$ by (3). The resulting lattice vector has first coordinate $qH\sim b$ with $q>0$, and angle coordinates bounded by $2b/c$. These bounds tend to zero by (3).

Use principal logarithms of the selected images divided by $h$ for the nodes $z_i$. Their arguments before division are small, so conjugation is respected. The real part for each image is the contribution of a representative multiplied by $e/G_q$. Counting each selected image once therefore gives the sum and lower bound in (2). Since $h\ge (\rho/2)qH/R^2$ eventually, we may take $M=2+C_\rho R^2/c$ for a sufficiently large constant. Then

~~~math
          \ln M\ll_\rho R(\ln R+E_{j+1}),\qquad
          \ln(1/h)\ge E_j/2-O(1).
~~~

This proves (2). The choice of $q$ uses only the angles and $H$.

## A quantitative exponential determinant estimate

For the nodes in (2) and real $v_j\in[0,L]$ write

~~~math
       A(v)=\frac{\det[e^{-z_i v_j}]_{i,j=1}^r}{\Delta(z)},\qquad
       \Delta(z)=\prod_{i\lt j}(z_j-z_i).
~~~

We claim that with $\gamma=e^{-R^4 W}$,

~~~math
       \left|\left\{v\in[0,L]^r:|A(v)|\le3\gamma\right\}\right|
                \lt e^{-2L},                                        \tag{4}
~~~

where the outer bars are unnormalized Lebesgue volume.

We give details of the interpolation estimates to make uniformity in $r$ explicit. For a function of a complex variable the divided difference of order $a$ on distinct nodes sends $x^k$ to zero for $k\lt a$ and to the sum of all monomials of degree $k-a$ in the $a+1$ nodes otherwise. This follows by applying the recursive difference quotient to $(1-tx)^{-1}$ and expanding in $t$. In particular the magnitude on nodes of modulus at most $B$ is at most $\binom{k}{a}B^{k-a}$ for $k\ge a$. We also use the derivative bound for divided differences on nodes in a convex set, namely the supremum of the absolute derivative of order $a$ there divided by $a!$. For entire functions this follows by averaging the derivative at convex combinations with uniform weights on the simplex and dividing by $a!$. To verify the formula on $x^k$, expand the derivative and use that the average of $\prod_{i=0}^a t_i^{p_i}$ on the standard simplex is $a!\prod_i p_i!/(a+\sum_i p_i)!$ by iterated integration. The result is the monomial sum above. Power series then give the stated bound.

First replace the rows of the determinant by successive divided differences in $z$ at the first one, first two and so on of the nodes. The change divides the determinant by $\Delta(z)$ because the transformation is triangular with the reciprocal products of node gaps on the diagonal. The entries in row $a+1$ are bounded by $(1+L)^a/a!$ using $\Re z_i\ge0$. For differentiation in one $v_j$, apply the same bound to $-z e^{-zv_j}$ with an additional factor $M+r$. Expansion by permutations gives

~~~math
     |A(v)|+\max_j|\partial_j A(v)|\le\exp(C R^2 W).                  \tag{5}
~~~

Next put $\ell=e^{-R^3}/M$. If the $v_j$ are distinct in an interval $[u,u+\ell]\subset[0,L]$, then

~~~math
        |A(v)|\ge\frac{e^{-u}|\Delta(v)|}
                                {2\prod_{a=0}^{r-1}a!}.              \tag{6}
~~~

Factor out $e^{-z_i u}$ in each row. Rescale the nodes and times to $w_i=z_i/M$ and $x_j=M(v_j-u)$, so $|w_i|\le1$, $|x_j|\le e^{-R^3}$ and $\Delta(w)\Delta(x)=\Delta(z)\Delta(v)$. Divide the remaining determinant by $\Delta(w)\Delta(x)$ using divided differences first in rows, then in columns. For the entry with orders $a,b$ the term from $(-wx)^k/k!$ has magnitude at most

~~~math
          \binom{k}{a}\binom{k}{b} e^{-R^3(k-b)}/k!
                   \quad(k\ge\max(a,b)).
~~~

Keeping just $k=b$ where present gives an upper triangular matrix with diagonal $(-1)^a/a!$. All entries of the full and truncated matrices are bounded by $e^4$ and each difference by $e^{4-R^3}$, by summing $4^k/k!$. Hence the determinant error is at most $r!r e^{4r-R^3}$, less than half of $1/\prod_{a\lt r}a!$ for large $R$. This proves (6) since $\sum_i\Re z_i=1$. The calculation only used $0\le v_j-u\le\ell$ and $0\le u\le L$, so it works as well for a shorter interval anywhere in $[0,L]$.

Consider any $f(x)=\sum_i d_i e^{-z_i x}$ and a measurable $E\subseteq[0,L]$ of relative measure at least $e^{-3L}$. Partition $[0,L]$ into equal intervals of length in $[\ell/2,\ell]$. At least one interval meets $E$ in relative measure at least $e^{-3L}$. In that interval choose $r$ points of $E$ separated by $\ell e^{-3L}/(8r)$, by successively removing neighborhoods of that radius. Equation (6) bounds $|A|$ at these points below by $\exp(-C R^2 W)$. Replacing any one point by any $x\in[0,L]$ gives the upper bound (5). Cramer's rule for the columns therefore gives

~~~math
          \sup_{[0,L]} |f|\le \exp(C R^2 W)\sup_E |f|.                 \tag{7}
~~~

This bound also applies to $A$ in any single variable with all others fixed. If the set in (4) had volume at least $e^{-2L}$, its relative volume would be at least $e^{-2L}L^{-r}$. For a set of relative volume $p$, the base points with one-dimensional fibers of relative measure at least $p/2$ have relative volume at least $p/2$, by averaging. Use (7) on those fibers and iterate in the remaining variables. All the needed relative measures are at least $e^{-2L}L^{-r}2^{-r}\ge e^{-3L}$. It follows that $\sup |A|\le3\gamma\exp(C R^3 W)$ on the whole cube. This contradicts the lower bound $\exp(-C R^2 W)$ just obtained at a separated list of points. Thus (4) holds.

## A return test in a block of scaled length $D$

Consider independent digits taking the values $0,1,-1$ with probabilities $1-h,h/2,h/2$. At the powered unit $\beta$ we prove

~~~math
    \limsup_{n\to\infty}\frac1n
        \ln\Pr\left(\sum_{j=0}^{n-1}X_j\beta^j=0\right)
                         \le -(1-o(1))h .                            \tag{8}
~~~

A return implies a return at each of the selected conjugates. Reversing the digits and rescaling the equations by nonzero factors, we can use weights $e^{-z_i h j}$ in those coordinates. Measure time in units of $h$ per position. The following parameters refine the [block test for bounded complex logarithms](../2026-12-13/what-the-largest-expanding-conjugates-force-in-one-cosine-tail.md#bounded-complex-logarithms).

Take bins of $\lfloor\theta/h\rfloor$ sites with $\theta=\exp(-R^5 W)$. Their actual scaled length $b$ lies in $[\theta/2,\theta]$ by (2). A chunk consists of $K=\lfloor L/b\rfloor$ bins, of total length $L'=Kb\sim L$. A full block consists of $J=\lceil R^{10}W/L'\rceil$ chunks, so

~~~math
           D=JL'\sim R^{10}W,\qquad D=o(\ln(1/h)).
~~~

A bin is a singleton if it contains exactly one nonzero digit. A chunk succeeds if it has at least $r$ singleton bins and $|A|>\gamma$ everywhere on the closed product of the first $r$ such bin intervals, measured from the start of the chunk.

The probability of failure is at most $\exp(-L'+o(L'))$. Indeed a bin is a singleton with probability $p=b(1-h)^{b/h-1}=b(1-O(b))$. The binomial probability of fewer than $r$ singletons is at most

~~~math
     \exp(-p(K-r))\sum_{i=0}^{r-1}(Kp)^i/i!
                       \le\exp(-L'+o(L')),
~~~

since $r\le R$ and $L=R^3$. By (5), $A$ oscillates by less than $\gamma$ on each product of bin intervals, as $r b\exp(CR^2 W)\lt \gamma$ eventually. Every failing product rectangle is therefore in the set in (4). The probability of any particular ordered list of first singleton bins is at most $p^r\le b^r$, their product volume. These rectangles have disjoint interiors, so (4) bounds this second failure probability by $e^{-2L}$. Different chunks use independent digits.

Call a full block good if it has at most $10D$ nonzero digits. Its bad probability is at most $e^{-3D}$, by the exponential moment at parameter one of a binomial variable of mean $D$. Freeze the digits of the last partial block, the good or bad labels and all bad block digits. The good blocks are independent with their conditional good law.

### Bounding the later contributions

Read good blocks from earliest to latest. Consider the current good block and scale each coordinate equation to put time zero at the block's start. Multiply coordinate $i$ by $e^{D z_i}$. For any vector of readings respecting conjugation use the coefficients of its interpolating polynomial of degree below $r$ in the variable $z$, evaluated at $z_1,\ldots,z_r$. These are $r$ real coordinates by uniqueness and conjugation symmetry.

Each digit at scaled time $D+u$ relative to this block contributes up to sign the values of $e^{-uz}$. Its Newton divided difference of order $a$ has magnitude at most

~~~math
           \frac{u^a e^{-u/R^2}}{a!}
                  \le(2R^2)^a e^{-u/(2R^2)} .
~~~

This uses (2) and the derivative bound proved above. Each Newton basis polynomial of degree $a$ has coefficient absolute sum at most $(1+M)^a$. Thus the later good blocks contribute in each real coordinate at most

~~~math
           B_0=20 D r\big(2R^2(1+M)\big)^r ,
           \qquad r\ln(2B_0+2)=o(D).                                 \tag{9}
~~~

Indeed the block $j$ places after the current one has $u\ge(j-1)D$ and if good contributes at most $10D$ digits. The geometric series has sum at most two. All frozen digits and previous good blocks go into a fixed target. Hence the current reading, in the real coordinates just described, must lie in a translated box with half side $B_0$. This test depends on the past and on the frozen data only.

### Conditioning on a successful chunk

First evaluate the probability of the box test under independent digits in the current block. If the first successful chunk starts at scaled time $t$, retain the digits in its first $r$ singleton bins. Condition on all bin counts, the signs of the selected digits and all digits outside the selected bins. The selection depends only on bin counts. The $r$ selected times remain independent, each uniform on its bin's discrete sites.

Add independent uniform shifts in $[0,h]$ to those times to obtain independent continuous uniforms on the bin intervals. The change in each real coordinate from all such shifts is at most one for sufficiently small $H$. To see this, the derivative in scaled time $x$ of $e^{(D-x)z}$ is $-z e^{(D-x)z}$. Its Newton divided differences up to order $r-1$ are bounded by $(M+r)(1+D)^r e^D$, since $0\le x\le D$ and $\max_i\Re z_i\le1$. Changing to monomial coefficients as above bounds the total error by

~~~math
           h r^2 (1+M)^r(M+r)(1+D)^r e^D=o(1)
~~~

using (2) and $D\sim R^{10}W$. Therefore whenever the discrete test passes, the continuous variables pass the test with half side $B_0+1$.

Write $v_j$ for the selected continuous times relative to the chunk start. The Jacobian determinant of their contribution in the real coordinates has modulus

~~~math
          e^{D-t}\left|\prod_{i=1}^r z_i\right||A(v)|
                         \ge e^{D-t}R^{-2r}\gamma .                   \tag{10}
~~~

Indeed in the complex evaluation coordinates the derivative columns have entries $\pm z_i e^{(D-t)z_i}e^{-v_j z_i}$. Changing from real coefficient columns to the complex evaluation columns multiplies the determinant by $\Delta(z)$, giving (10).

This real map is injective on the bin rectangle. Its Jacobian has a strict constant sign by (10). Given two points in the rectangle, average each derivative column along the segment between the corresponding single time coordinates, using the unmodified column if those coordinates agree. Since each column depends on its own time only, the determinant of the averaged columns is an average of determinants on the rectangle, by multilinearity. It has the same strict sign. The averaged matrix sends the input difference to the output difference, proving injectivity.

By change of variables the conditional probability of passing the enlarged test is at most

~~~math
         (2B_0+2)^r b^{-r} R^{2r}\gamma^{-1} e^{t-D}
                              =\exp(t-D+o(D)).
~~~

The error in the exponent is uniform in the target and in $t$. In particular $r\ln(1/b)\ll R^6 W$ and $\ln(1/\gamma)=R^4 W$, both $o(D)$.

The probability of all chunks before time $t$ failing is at most $\exp(-t+o(D))$ by independence. Sum over possible first successes, using $\ln J=o(D)$, and add the probability $\exp(-D+o(D))$ bounding complete failure. Thus each box test costs a probability at most $\exp(-D+o(D))$. Conditioning the block to be good multiplies this bound by at most $(1-e^{-3D})^{-1}$, with no change in the stated exponent.

Multiply the successive conditional bounds over good blocks. Averaging over the independent labels, the full return probability is bounded above by

~~~math
          \left(e^{-D+o(D)}+e^{-3D}\right)^{\lfloor nh/D\rfloor}.
~~~

The floor counts the full blocks. Letting $n$ tend to infinity first proves (8).

## Restoring the original pressure

The one-site characteristic function of these digits is $1-h+h\cos y$. It is positive for $h\lt 1/2$, and uniformly in $y$,

~~~math
          e^{h\cos y}\le e^{h+O(h^2)}(1-h+h\cos y).
~~~

Fourier inversion and (8) now give $P_\beta(h)=o(h)$.

For clarity the [power inequality](../2026-12-13/what-the-largest-expanding-conjugates-force-in-one-cosine-tail.md#choosing-the-power-and-restoring-its-exact-rate) uses no bound on $q$ and gives

~~~math
                  P_\alpha(t)\le(e/q)P_\beta(qt/e).                   \tag{11}
~~~

Here $e\le q$ since $\alpha$ is a root of $T^q-\beta$ over $\mathbb Q(\beta)$. At width $qN$ group the exponents by their residues modulo $q$. Take all $q$ cyclic translates of $e$ consecutive residues, each residue being used $e$ times. Within each translate the corresponding powers indexing the residues are independent over $\mathbb Q(\beta)$, since they differ from a common scalar times $1,\ldots,\alpha^{e-1}$ only by factors in that field, including across a wrap. Therefore their additive copies of $\mathbb Z[\beta]$ form a direct sum. The restricted characters there are independent Haar characters, as is seen by integrating every nontrivial character of the direct sum. The exponential integrand at $t$ is the geometric mean over translates of the group integrands at $qt/e$. Hölder and independence bound the integral by the $`e`$th power of the width $N$ integral at $\beta$ with coupling $qt/e$. Taking log per site and the width limit proves (11).

Apply (11) at $t=G_q$, so $qt/e=h$. Thus $P_\alpha(G_0)\le P_\alpha(G_q)=o(G_q)=o(H)$ by monotonicity. Since $|G-G_0|\le2H/R$, this gives $P_\alpha(G)=o(H)$ along the chosen subsequence. All limits of $G/H$ have been covered. Monotonicity and the Lipschitz bound now prove (1).

Thus for any sequence an excess $P_\alpha(H)/H\ge\epsilon$ forces at least $(\epsilon-o(1))H$ of the log mass outside the $R$ largest contributions on each side of the unit circle. Under the additional assumption that no quotient of distinct conjugates is a root of unity, the [fourth moment bound from products of conjugates](the-fourth-moment-from-products-of-conjugates.md) also forces a positive fraction of the mass on a vanishing fraction of all conjugates. These two restrictions still allow intermediate distributions, so the general pressure law remains open.
