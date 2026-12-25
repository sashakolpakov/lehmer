# The full distinct sum count after many parity checks

## A condition on the free bits

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x$ a multiplier of order at least $n$ in $\mathbb F_p^\times$. Use the sites $`D=\{0,\ldots,n-1\}`$. Write

~~~math
        f(b)=\sum_{i\in D}b_i x^i\bmod p,\qquad
        S=\ln |f(\{0,1\}^D)|,\qquad s=S/n,\qquad L=\ln(1/s).
~~~

Use the same formula for integer vectors. Let $C\le\mathbb F_2^D$ be a linear code and $G$ a generator matrix with independent rows. Write $g(I)$ for its column rank on $I\subseteq D$, equivalently the dimension of the projection of $C$ onto $I$. Suppose that

~~~math
                   g(I)\ge \rho |I|\qquad(I\subseteq D)               \tag{1}
~~~

for some $0<\rho\le1$. For a coset $V$ of $C$ put $S_V=\ln|f(V)|$ using bit representatives. The following estimates hold for sufficiently small $s$ with absolute constants.

**Theorem 1.** If $\rho>1/2$, then every coset satisfies

~~~math
      \boxed{\displaystyle
          S-S_V\ll \frac{S}{L}\ln\frac{2}{2\rho-1}.}                  \tag{2}
~~~

**Theorem 2.** For any $\rho>0$, let $\mathcal F$ be any nonempty family containing a proportion $e^{-D_0}$ of the cosets. Its average loss satisfies

~~~math
      \boxed{\displaystyle
         S-\mathbb E_{V\in\mathcal F} S_V
            \ll \frac{S}{L}\ln\frac{2+D_0 L/S}{\rho}.}                \tag{3}
~~~

For example, for fixed $\rho,\epsilon>0$, as $s\to0$ the proportion of cosets with $S_V\le(1-\epsilon)S$ is at most

~~~math
                      \exp(-S s^{-c\epsilon})                         \tag{4}
~~~

for some absolute $c>0$. Indeed apply (3) to this family. If it is nonempty, then $D_0\ge(S/L)(\rho e^{c_1\epsilon L}-2)$ for an absolute $c_1>0$, which suffices on taking $c<c_1$.

These are estimates for the number of distinct sums at the original multiplier. The [earlier uniform estimate](the-number-of-distinct-ordinary-sums-in-every-binary-affine-subspace.md#a-loss-in-one-class-forces-exponential-growth) has a relative error term proportional to the number of independent parity checks divided by $n$. Here (2) allows close to half as many independent checks as positions, under (1). For instance one may group the positions into arbitrary disjoint triples and prescribe each triple's parity. Unused positions remain free. This gives (1) with $\rho=2/3$, since on a triple every two coordinates are free. If **one** such prescription gives $S_V\le(1-\epsilon)S$, then

~~~math
                          S\ge n e^{-C_0/\epsilon}                   \tag{5}
~~~

with an absolute $C_0$ for $0<\epsilon<1$, by (2) and enlargement of $C_0$ for rates outside its range. More generally one can partition the sites into groups of size at most $b$ and use a single bit per group, with arbitrary prescribed complements relative to its first site. Then $\rho=1/b$ works, and (4) applies for fixed $b$ when the relative complements are chosen independently and uniformly. We have no general construction of the loss in (5).

## Choosing bases with controlled probabilities

We record the elementary facts about column bases used in both arguments. Suppose a matrix on $D$ over a field has column rank function $r$ and total rank $k$. If $r(I)\ge\delta |I|$ for every $I$, there is a distribution on its bases $T$ with inclusion probabilities $p_i\ge\delta$. Indeed for arbitrary nonnegative weights $w_i$, greedy choice in decreasing order gives a basis of weight

~~~math
         \int_0^\infty r(\{i:w_i\ge t\})\,dt
                              \ge\delta\sum_i w_i .
~~~

Separation of the convex hull of basis indicators from the orthant with coordinates at least $\delta$ would contradict this, since a separating functional bounded below on that orthant must have nonnegative weights. Dually, if

~~~math
                  k-r(D\setminus I)\le\delta |I| \quad(I\subseteq D),
~~~

there is a distribution with $p_i\le\delta$. Use a basis of least weight by greedy choice in increasing order. Its weight is the integral of $`k-r(D\setminus\{i:w_i\ge t\})`$ and is at most $\delta\sum_i w_i$. The corresponding separation uses the orthant bounded above instead.

For either prescription we can keep the marginals and ensure

~~~math
 \mathbb E\prod_{i\in T}z_i\ \le\ \prod_i(1-p_i+p_i z_i)
 \quad\text{if all }z_i\in[0,1]\text{ or all }z_i\ge1 .              \tag{6}
~~~

To see this take a finite convex combination of bases giving the marginals. For two different bases $A,B$ of positive weights $\alpha,\beta$, choose $i\in A\setminus B$. There is $j\in B\setminus A$ such that both $A-i+j$ and $B-j+i$ are bases. Indeed in the span of the columns the change of basis matrix and its inverse have product equal to the identity. In the diagonal entry at $i$ some term at $j$ is nonzero and both corresponding replacement determinants are nonzero. A column common to both bases cannot furnish such a term.

Make the first replacement with probability $\beta/(\alpha+\beta)$ and otherwise the second. The current vector of weighted inclusion probabilities changes by a mean zero increment parallel to $e_i-e_j$. The right hand side of (6) is concave along this direction by the sign condition on the $z_i$. Continue with these two bases until identical, then combine their weights. Iteration leaves a single random basis. The marginals are preserved in expectation, and concavity proves (6).

In particular distinct membership indicators have nonpositive covariance by setting two $z_i$ to zero and all others to one. Their covariance matrix has row sums zero, since the size is fixed. Consequently

~~~math
     \mathop{\mathrm{Cov}}(\mathbf1_T)\preceq \tfrac12 I .             \tag{7}
~~~

Indeed in each row the sum of absolute values is twice the variance, at most $1/2$.

### Two disjoint check bases

Take a parity check matrix $A$ of $C$ of full row rank $k$, with columns $v_i$ and column rank function $r$. Since the kernel of projection onto $I$ inside $C$ consists of the codewords supported on $D\setminus I$, (1) gives

~~~math
       k-r(D\setminus I)=|I|-g(I)\le(1-\rho)|I| .                    \tag{8}
~~~

For $\rho>1/2$ we will choose a random union $R$ of two disjoint column bases of $A$ satisfying (6) and

~~~math
                 \Pr(i\in R)\le 2(1-\rho) .                          \tag{9}
~~~

Use the columns $w_i=(v_i,t_i v_i)$ over the rational function field in independent variables $t_i$ over $\mathbb F_2$. A set of $2k$ of them is independent exactly when it splits into two bases. Indeed in the determinant expansion along the last $k$ rows, the monomial for each choice of bottom columns is distinct. Its coefficient is the product of the two minors.

The rank $r_2$ of the stacked columns satisfies

~~~math
              r_2(J)=\min_{I\subseteq J}\{2r(I)+|J\setminus I|\}.
~~~

The upper bound follows by counting dimensions. For the converse let $I$ consist of those indices of $J$ appearing with a nonzero coefficient in some dependence among the $w_i$ in $J$. All dependences are supported there. For each $i\in I$ differentiate one such dependence formally in $t_i$. The resulting equation expresses $(0,v_i)$ in the span of the $w_j$ on $I$ since the coefficient at $i$ in the original dependence is invertible. Subtracting its multiple from $w_i$ gives $(v_i,0)$ as well. Thus $r_2(I)=2r(I)$, and adjoining the other columns raises rank by their number. This proof also covers $I=\varnothing$.

It follows that $r_2(D)=2k$ and $2k-r_2(D\setminus J)\le 2(1-\rho)|J|$. Indeed for $I\subseteq D\setminus J$ use (8) to get

~~~math
      2k-2r(I)-|(D\setminus J)\setminus I|
          \le 2(1-\rho)|J|+(1-2\rho)|(D\setminus J)\setminus I|.
~~~

Apply the upper marginal construction to this matrix to obtain (9).

## Comparing an encoded word to the distinct sums

Let $a$ be minus the log collision probability of $f$ on independent fair bits. Define

~~~math
  P_\lambda=-\ln\mathbb E_{z\in\mathbb F_p}
       \exp\left(-\lambda\sum_{i\in D}(1-\cos(2\pi zx^i/p))\right).
~~~

We use the [full list estimates (3)–(4)](the-number-of-distinct-ordinary-sums-in-every-binary-affine-subspace.md#two-estimates-for-the-full-list) with one uniformity detail. Whenever $s^{1/4}\le\lambda\le1$,

~~~math
              P_\lambda\ge a-O\left(\frac SL\ln\frac2\lambda\right).
                                                                         \tag{10}
~~~

Indeed the convexity bound on $e^{-\lambda t}$ for $0\le t\le2$ in that proof gives the [biased collision estimate (3)](../2026-12-22/two-collision-bounds-for-the-central-coefficient.md#the-bounds) with parameter $\beta=1-e^{-2\lambda}\gg\lambda$. The degree there is $O(S/L)$, the fair collision rate $a/n$ is comparable to $s$ and $n\exp(-c\beta/\sqrt{s})\ll S/L$.

We also recall the [entropy upper bound by projection](the-number-of-distinct-ordinary-sums-in-every-binary-affine-subspace.md#randomizing-a-representative). There is an orthogonal projection $E$ onto $h\ll S/L$ orthonormal coordinates such that for any random integer vector $Q$ of finite second moment and any fixed $\mu\in\mathbb R^n$,

~~~math
       \mathsf H(f(Q))\le a+O(S/L)
          +\frac h2\ln\left(1+\frac{\mathbb E\|E(Q-\mu)\|^2}{h}\right).
                                                                         \tag{11}
~~~

Use zero for the last term when $h=0$. Indeed take the projection off the span of the minimizing relation lattice at price $\ln\sqrt2$ on $D$. By (7) of the cited note with no deletions this lattice is saturated, has codimension $h$ and log determinant at most $a+O(S/L)$. Thus $EQ$ determines $f(Q)$, and the projected integer lattice has reciprocal determinant. Add independent uniform noise on its centered Voronoi cell of squared radius at most $h/4$. The radius bound follows by successive rounding in orthogonalized coordinates of any $h$ independent projected coordinate vectors, whose lengths are at most one. The Gaussian entropy bound in dimension $h$ gives (11).

Choose $U$ uniformly on one representative of every sum in the full list. Thus $\mathsf H(U)=S$. Independently choose $V$ from the family under consideration, using one fixed coset in Theorem 1. Given $U,V$ we construct a random $B\in V$. For an integer $m$ to be specified set $Y=f(B)$ and $Q=U-mB$. Then

~~~math
 \begin{aligned}
       \mathbb E S_V &\ge \mathsf H(Y\mid V)
       =S+\mathsf H(Y\mid U,V)-\mathsf H(U\mid Y,V)
       \\ &\ge S+\mathsf H(Y\mid U,V)-\mathsf H(f(Q)).
 \end{aligned}                                                         \tag{12}
~~~

In fact $mY+f(Q)$ determines $f(U)$, hence $U$. All vector operations in $Q$ are over the integers.

## Every coset above one half

Put $\delta=2\rho-1$, take $m=\lceil 2/\delta\rceil$ and choose $R$ as in (9) independently of $U$. For each $i\notin R$, independently copy $U_i$ with probability $1/(m q_i)$, where $q_i=\Pr(i\notin R)\ge\delta$. Otherwise draw a fresh fair bit. Complete uniformly on $R$ subject to the prescribed parity checks. This works for every choice off $R$ because the columns in $R$ have rank $k$.

### Bounding the error in the representative

Every completion bit is individually fair even after revealing all the bits off $R$, since one can remove any single column from $R$ without losing rank. The conditional covariance matrix of the completion bits has norm at most $1/2$. To see this, on the affine space of completions the bits are affine functions of independent fair bits. Two are pairwise independent unless their nonzero linear parts agree. If $t$ of the linear parts agree, projection of the completion space to these sites has dimension one. As in (8), removing them drops the check rank by $t-1$. One of the two bases loses at most $t/2$ sites, so $t\le2$. The covariance therefore splits into blocks of size at most two with entries of absolute value at most $1/4$.

Given $U,R$ the mean of bit $i$ is

~~~math
                \tfrac12+\frac{\mathbf1_{i\notin R}}{m q_i}
                                      (U_i-\tfrac12).
~~~

Averaging in $R$ makes the mean of $Q$ constant in $U$. Conditional on $U,R$ the covariance of $B$ has norm at most $1/2$ by the preceding completion bound and independence off $R$. For the covariance in $R$ of the displayed means use (7) and $m q_i\ge2$. Thus $\mathop{\mathrm{Cov}}(Q)\preceq O(m^2)I$. Taking $\mu=\mathbb E Q$ in (11) gives

~~~math
                 \mathsf H(f(Q))\le a+O((S/L)\ln(2/\delta)).         \tag{13}
~~~

### Bounding the conditional atoms

For $z\in\mathbb F_p$ put $\theta_i=\pi z x^i/p$ and

~~~math
       w_i=\max(|\cos\theta_i|,|\sin\theta_i|),\qquad
                 d_i=1-\cos(4\theta_i).
~~~

Then $w_i\le e^{-d_i/16}$ since $\cos^4\theta_i+\sin^4\theta_i=1-d_i/4$.

Given $U,R$ and the set $I$ of fresh bits outside $R$, the bits on $I\cup R$ are uniform under the remaining equations. Expand the parity constraints as in the [Walsh calculation](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#fourier-inversion-on-the-affine-space). In absolute value the characteristic function of $Y$ at $z$ is at most

~~~math
         \sum_{b\in\mathbb F_2^k}
              \prod_{i\in I\cup R} g_i(b\cdot v_i),\qquad
             g_i(0)=|\cos\theta_i|,\quad g_i(1)=|\sin\theta_i| .
~~~

Indeed the affine indicator divided by its density is a signed sum of the binary row characters, and a fair bit in each term gives the indicated factor. Bound each factor on $I$ by $w_i$. Apply Cauchy–Schwarz to the two basis products on $R$. For each basis the sum of the squared products over $b$ is one since the binary patterns range over the whole cube. The bound is therefore $\prod_{i\in I}w_i$.

Each site off $R$ is fresh independently with probability at least $1/2$. Averaging over that choice gives at most $\prod_{i\notin R}(1+w_i)/2$. To average in $R$ use (6) with $z_i=2/(1+w_i)$. Consequently for an absolute $c>0$,

~~~math
       |\mathbb E[e^{2\pi i zY/p}\mid U,V]|
         \le \prod_{i\in D}\big(1-q_i(1-w_i)/2\big)
         \le \exp\left(-c\delta\sum_{i\in D}d_i\right).
~~~

Since $2z$ is uniform when $z$ is uniform, Fourier inversion bounds each conditional atom by $\exp(-P_{c\delta})$, taking $c\le1$. For $c\delta\ge s^{1/4}$ this gives $\mathsf H(Y\mid U,V)\ge a-O((S/L)\ln(2/\delta))$ by (10). Together with (12)–(13) this gives (2). For $c\delta<s^{1/4}$ the trivial loss $S$ already gives (2) after adjusting the absolute constant.

## Any positive proportion of free bits

We prove (3). First choose $V$ uniformly from all cosets. By (1) and the basis construction choose a random basis $T$ of the generator columns with $p_i=\Pr(i\in T)\ge\rho$ and (6), independently of $U,V$. Put $m=\lceil 2/\rho\rceil$. On $T$ independently copy $U_i$ with probability $1/(m p_i)$ and otherwise use a fresh fair bit. Complete uniquely in $V$. Indeed the projection of $C$ to $T$ is an isomorphism. In particular with an unrestricted uniform coset the bits off $T$ are independent fair bits independent of the bits on $T$ given $U,T$. We obtain the law of interest by conditioning on $V\in\mathcal F$. This does not change the marginal laws or independence of $U$ and $T$.

### Averaging over the right sides

Fix $U,T$ and the set $I\subseteq T$ of fresh bits. Write $h$ for the vector of bits on $T$ in this paragraph only. The bits off $T$ have the form $Mh+\sigma$ over $\mathbb F_2$, with $M$ determined by $C,T$ and $\sigma$ in bijection with the coset label. Write $\varphi$ for the characteristic function at frequency $z$ of $Y$ conditioned on $U,T,I,V$. For an unrestricted uniform coset,

~~~math
                \mathbb E_V |\varphi|^2\le\prod_{i\in I}w_i^2 .       \tag{14}
~~~

Indeed expand the unit modulus function
$y\mapsto\exp(2\pi i\sum_{i\notin T}zx^i y_i/p)$
on the outside bits in binary characters. After substituting $Mh+\sigma$ and averaging the fresh bits, each character coefficient is multiplied by a factor of modulus at most $\prod_{i\in I}w_i$ since the coordinate factors are absolute sines or cosines. The characters in $\sigma$ are orthogonal for the uniform coset. The original squared coefficients sum to one by Parseval, giving (14).

Write $\psi_V=\mathbb E[e^{2\pi i zY/p}\mid U,V]$. By Jensen, (14), fresh probabilities at least $1/2$ and (6) with factors at most one,

~~~math
 \begin{aligned}
          \mathbb E_V|\psi_V|^2
           &\le \mathbb E_T\prod_{i\in T}\frac{1+w_i^2}{2}
             \le\prod_i(1-p_i(1-w_i^2)/2)
           \\ &\le \exp\left(-c\rho\sum_i d_i\right).
 \end{aligned}                                                         \tag{15}
~~~

For any real $q\ge2$, Hölder and $|\psi_V|\le1$ give

~~~math
       \mathbb E_{V\in\mathcal F}|\psi_V|
          \le e^{D_0/q}(\mathbb E_V|\psi_V|^2)^{1/q}.
~~~

Fourier inversion bounds the average over $\mathcal F$ of the largest conditional mass by $\exp(D_0/q-P_{c\rho/q})$ for each $U$. Using convexity of the negative logarithm, now under the law conditioned on $V\in\mathcal F$,

~~~math
                  \mathsf H(Y\mid U,V)\ge P_{c\rho/q}-D_0/q .         \tag{16}
~~~

### The cost of restricting the right sides

Under the unrestricted coset law, $\mu=\mathbb E Q$ is constant even conditionally on $U$. We claim, for every $v\in\mathbb R^n$,

~~~math
        \mathbb E\exp(\langle v,Q-\mu\rangle)
                            \le\exp(C_1m^2\|v\|^2).                  \tag{17}
~~~

Given $U,T$ the coordinates are independent, each in an interval of length $m$, so the fluctuations about their conditional means satisfy this bound by the bounded interval exponential moment inequality. For the conditional means before multiplication by $-m$, we have

~~~math
             \mathbb E[B_i\mid U,T]=\tfrac12+
                   \frac{\mathbf1_{i\in T}}{m p_i}(U_i-\tfrac12).
~~~

Thus their centered contribution to the exponent in (17) is a sum of terms $b_i(\mathbf1_{i\in T}-p_i)$ with $|b_i|\le m|v_i|$. For terms of one sign (6) bounds the exponential moment by that for independent indicators of the same marginals, by taking $z_i=e^{b_i}$ there and one elsewhere. For both signs split the sum in two and apply Cauchy–Schwarz, using twice the coefficients in the two bounds. The bounded interval inequality again proves (17).

Use an independent standard Gaussian vector $Z\in\mathbb R^h$ in (17) with $v=c_2 E^{\mathsf T}Z/m$. Integrating first in the Gaussian on the left and taking $c_2$ sufficiently small on the right gives

~~~math
           \mathbb E\exp(c_3\|E(Q-\mu)\|^2/m^2)\le e^{O(h)}
~~~

for an absolute $c_3>0$. Conditioning on $V\in\mathcal F$ costs at most the factor $e^{D_0}$. Jensen therefore bounds the conditional mean squared norm by $O(m^2(h+D_0))$. Applying (11) under this conditioned law gives

~~~math
            \mathsf H(f(Q))
                  \le a+O\left(\frac SL\ln\frac{2+D_0 L/S}{\rho}\right),
                                                                         \tag{18}
~~~

since $h\ll S/L$ and $t\ln(1+D_0/t)$ is increasing for positive $t$.

Finally set $q=\max(2,D_0 L/S)$ in (16). Then $D_0/q\le S/L$. If $c\rho/q\ge s^{1/4}$, (10) shows that the lower bound in (16) is $a$ up to the error of (18). Substitution in (12) proves (3). Otherwise $\ln((2+D_0L/S)/\rho)\gg L$ for small $s$, and the trivial bound $S$ suffices. This proves Theorem 2.
