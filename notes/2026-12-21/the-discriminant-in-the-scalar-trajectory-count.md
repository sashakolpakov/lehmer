# The discriminant in the scalar trajectory count

## A lower bound for the middle sum

Use the [scalar observation experiment](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-prime-cycle-and-the-change-of-coordinates) with $B=2^k$, $m\le k$ and $r=mk$. Write $Q$ for the polynomial of a retained input and $\alpha_i$ for its roots. Assume for some $\delta>0$ that

~~~math
  2H\le\ln2-\delta,\qquad H=\ln M(Q),\qquad
  D_Q=\ln m-\frac1m\ln|\mathop{\mathrm{disc}}Q|.
~~~

This holds with $\delta=0.05$ at every maximizer of either count $|Y_r|^{1/m}$ or $|Y_{2r}|^{1/m}$ for large $k$, including maximizers with the ceiling. Indeed [estimates (5)–(6)](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-cost-of-the-finite-window-is-logarithmic-per-position) give $H=h_k+O((\ln k)/k)$ in both cases, and the real root of $X^3-X-1$ gives $h_k<0.29$.

Put $\rho_i=|\ln|\alpha_i||$, using $1/0=+\infty$ in the formula

~~~math
   L_t=\left(\prod_{i=1}^m
       \ln\left(2+\min\left\{\frac{t}{m},\frac{1}{m\rho_i}\right\}\right)
            \right)^{1/m}.
~~~

**Theorem.** For sufficiently large $k$ depending on $\delta$, with absolute implied constants,

~~~math
 \boxed{\displaystyle
  \frac{e^{-D_Q/2}}{\sqrt{L_t}}
      \ll\frac{|Y_t|^{1/m}}{B e^{-tH/m}}\ll1
          \qquad(0\le t\le2r).}                                      \tag{1}
~~~

The same loss suffices for the sum at the join of two runs. For $0\le t\le r$,

~~~math
 \boxed{\displaystyle
  \frac{e^{-D_Q/2}}{\sqrt{L_t}}
   \ll\frac{|Y_t+x^tY_t|^{1/m}}B
   \asymp \frac1B\left(\frac{|Y_t|^2}{|Y_{2t}|}\right)^{1/m}
   \ll1.}                                                           \tag{2}
~~~

In particular $L_r\le\ln(2+k)$. For the coefficients of the scalar observation experiment, use any maximizer of **the second count** at each sufficiently large $k$. Then

~~~math
      \boxed{\displaystyle
       \frac{d_k}{b_k^2}\ll e^{D_Q/2}\sqrt{L_r}.}                    \tag{3}
~~~

Indeed the first count at that same input is a lower bound on its maximum, and ceilings cost at most a factor two each. This uses the discriminant loss only once. The bound does not give an absolute constant if the discriminant defect grows.

## Passing between integer and real lists

By the [exact recurrence (2)](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#exact-scalar-observations), $Q$ is irreducible and $Y_t$ counts the integer points in $B K_t$, where $K_t\subset\mathbb R^m$ consists of the initial $m$ coordinates of real lists

~~~math
      |z_j|\lt 1\quad (0\le j\lt m+t),\qquad
          \sum_{i=0}^m q_i z_{j+i}=0\quad(0\le j\lt t).
~~~

Write $U$ for the integral matrix advancing the initial coordinates by one step. The readings are injective on doubled boxes and shifting a trajectory agrees with multiplication by $x$.

Uniformly for $0\le t\le2r$,

~~~math
       (B/2)^m\mathop{\mathrm{vol}}K_t
          \le |Y_t|\le(2B)^m\mathop{\mathrm{vol}}K_t.                   \tag{4}
~~~

The lower bound follows by averaging a translate of $(B/2)K_t$ over a fundamental cube and subtracting a fixed point from the integer points obtained. For the upper bound we first find a nonzero integer vector in $(B/(2m))K_{t+m}$. The ball and lattice argument in [the proof of (4) for scalar observations](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-cost-of-the-finite-window-is-logarithmic-per-position) works for any real digit radius. At this radius and time the logarithm of the integer count divided by $m$ is at least

~~~math
       k\ln 2-\ln(2m)-(2k+2)H-O(\ln k)>0.
~~~

The first $m$ consecutive translates by $U$ of this vector are linearly independent by irreducibility. They lie in $(B/(2m))K_t$ and therefore the centered fundamental parallelepiped of their integer span lies in $(B/2)K_t$. Count points of $B K_t$ separately in each coset of this sublattice in $\mathbb Z^m$. The translates of the cell in a single coset have disjoint interiors and lie in $2B K_t$. Summing over the index, which equals the cell volume, proves (4).

The upper bound in (1) follows immediately. The graph $z\mapsto(z,U^t z)$ of $K_t$ lies in a ball of radius $\sqrt{2m}$ in its $m$-dimensional span, whose volume is at most $C^m$. Its volume multiplier $\det(I+(U^t)^{\mathsf T}U^t)^{1/2}$ is at least $e^{tH}$ by taking the exterior power corresponding to the expanding eigenvalues. Use (4).

For (2) the [integer joining argument (4)](the-middle-sum-and-two-series-of-trajectory-counts.md#joining-two-runs-at-any-overlap) gives the middle comparison, and the sum is contained in the doubled initial box. The real version gives

~~~math
      \mathop{\mathrm{vol}}(K_t+U^t K_t)\mathop{\mathrm{vol}} K_{2t}
                      \le 4^m(\mathop{\mathrm{vol}}K_t)^2 .             \tag{5}
~~~

Indeed in $(2K_t)^2$ use coordinates $(s,z)=(w+U^t z,z)$ of absolute Jacobian one. For $s\in K_t+U^t K_t$ choose one representation with $w,z\in K_t$. The fiber contains $z+K_{2t}$ in its second coordinate because $h\in K_{2t}$ gives $h,U^t h\in K_t$. Integration proves (5). With (4) this bounds the middle expression in (2) from below by an absolute constant times $`\mathop{\mathrm{vol}}(K_t+U^t K_t)^{1/m}`$.

## A Gaussian estimate in root coordinates

Write a real solution as $z_j=\sum_i c_i\alpha_i^j$, with conjugate coefficients for conjugate roots. Use one real coordinate per real root and coordinates $(a,b)$ for a conjugate pair with coefficients $(a\pm ib)/\sqrt2$. This is a unitary change of columns in the complex Vandermonde matrix, so the absolute Jacobian to the first $m$ real observations is $`|\mathop{\mathrm{disc}}Q|^{1/2}`$.

We use the following elementary Gaussian fact. The probability that a vector of independent standard real Gaussians belongs to an intersection of centered strips is at least the product of the individual probabilities. Indeed, rotate the last strip to a coordinate constraint. For the intersection of the preceding strips the conditional probability at that coordinate is even and nonincreasing in its absolute value. To see this, integrate the Gaussian density on the remaining coordinates by its level sets, which are centered balls. For each such ball the slice volumes of the preceding intersection restricted to the ball in the remaining coordinates have this monotonicity by central symmetry and Brunn–Minkowski. Conditioning on the last strip thus increases the probability of the preceding intersection. Induction proves the fact.

Put $R_i=\max(1,|\alpha_i|)$ and

~~~math
        \lambda_i=\ln(2+\min(t/m,1/(m\rho_i))).
~~~

For (1) choose independent centered real Gaussian coordinates of standard deviations

~~~math
          \frac{R_i^{-(t+m-1)}}{C_0\sqrt{m\lambda_i}}               \tag{6}
~~~

for a sufficiently large absolute $C_0$. For a conjugate pair the two standard deviations agree. At observation $j$ let $a=\min(j,t+m-1-j)$. The variance is bounded by

~~~math
 \frac1{C_0^2 m}\sum_i \frac{e^{-2a\rho_i}}{\lambda_i}
       \ll \frac{1}{C_0^2\ln(2+\min(a,t)/m)}.                       \tag{7}
~~~

Indeed $\min(a,t)/m\le(1+a\rho_i)\min(t/m,1/(m\rho_i))$ also with the stated convention at $\rho_i=0$. Taking logarithms after adding two, and using $\lambda_i\ge\ln 2$, proves the termwise bound. The probability of violating the strip $|z_j|\lt1$ is therefore at most $(2+\min(a,t)/m)^{-4}$ on choosing $C_0$ large. The sum of these bounds is $O(m)$ by grouping $a$ in blocks of length $m$, with at most $m$ remaining positions if $a>t$. The Gaussian fact gives probability at least $e^{-O(m)}$ for the entire list.

Divide this probability by the maximum density and apply the Jacobian. We get

~~~math
      \mathop{\mathrm{vol}}(K_t)^{1/m}
        \gg \frac{|\mathop{\mathrm{disc}}Q|^{1/(2m)}}{\sqrt{m L_t}}
                 e^{-(t+m-1)H/m}.
~~~

Since $H\le(\ln 2)/2$, equation (4) proves (1).

For the middle sum use instead the standard deviations

~~~math
                    \frac{R_i^{-(m-1)}}{C_0\sqrt{m\lambda_i}}.
~~~

Use the modes $|\alpha_i|\le1$ to form the first list, and the modes $|\alpha_i|>1$ with coefficients $c_i\alpha_i^{-t}$ to form the second. If both lists are bounded by one through time $t+m-1$, the first $m$ coordinates of the entire solution lie in $K_t+U^t K_t$. For the first list the variance estimate (7) holds by decay from the left endpoint. For the second it holds by decay from the right endpoint, including the factor $R_i^{-(m-1)}$. The strip argument for these two lists again gives probability at least $e^{-O(m)}$. The same Jacobian now gives

~~~math
      \mathop{\mathrm{vol}}(K_t+U^t K_t)^{1/m}
        \gg \frac{e^{-D_Q/2}}{\sqrt{L_t}}e^{-(m-1)H/m}.
~~~

Apply (5) and the comparison following it to finish (2).

## The loss from joining two intervals increases up to a constant

Write $v_j\in\mathbb Z^m$ for the coordinates of $X^j$ modulo $Q$ in the power basis. Let $M_t$ be the largest absolute determinant of a selection of $m$ columns $v_j$ from $0\le j<m+t$. Equivalently this is the largest finite index of the subgroup generated by $m$ selected powers in the additive group of $\mathbb Z[X]/(Q)$. Put

~~~math
    F(t)=\frac1m\ln M_t\quad\text{or}\quad
    F(t)=\frac1m\ln\frac{|Y_0|}{|Y_t|},
             \qquad \Delta_F(t)=2F(t)-F(2t).
~~~

For either choice, at every $0\le s\le t$,

~~~math
                         \Delta_F(t)\ge\Delta_F(s)-O(1).             \tag{8}
~~~

To see this, for nonnegative integers $a,b,c$ we prove

~~~math
              F(a+b+c)+F(b)\le F(a+b)+F(b+c)+O(1).
~~~

For the indices use intervals of $m+a+b$ and $m+b+c$ powers overlapping in $m+b$ powers. Translating an interval does not change its maximum determinant since multiplication by $X$ is unimodular. Use a basis of determinant $M_b$ in the overlap. Write a maximizing selection in the union in this basis and split its columns between the two intervals, assigning shared columns to either one. Expand the determinant along the first group of columns. Each minor from this group has modulus at most $M_{a+b}/M_b$ by completing it with complementary basis vectors from the overlap. The other minors are bounded by $M_{b+c}/M_b$. There are at most $2^m$ terms, proving the claim.

For the counts use the [joining argument](the-middle-sum-and-two-series-of-trajectory-counts.md#joining-two-runs-at-any-overlap) with unequal lengths. Map the two integer lists with initial vectors $z,w$ and durations $a+b,b+c$ to $U^a z+w$. The image has duration $b$ with doubled digit bound. In each fiber a difference of first vectors determines the difference of the pair and has duration $a+b+c$ with doubled bound. Partitioning by residues modulo four as in the linked argument costs at most $4^m$ for each doubled bound. This proves the same inequality. Apply it with overlaps $b=s$ to the two pairs of durations $(t,t+s)$ and $(t,2s)$, then add to obtain (8).

Two further bounds on the minors valid for all $t$ are

~~~math
          M_t\le e^{(t+m-1)H+mD_Q/2},\qquad
          M_{2t}\ge 2^{-m}e^{tH}M_t .                              \tag{9}
~~~

Indeed evaluate the selected columns at the roots and use Hadamard on the rows of the resulting power matrix. Its determinant has modulus $`M_t\sqrt{|\mathop{\mathrm{disc}}Q|}`$ for a maximizing choice. In the basis of such a choice let $A$ be multiplication by $X^t$. The $2m$ columns of $[I,A]$ represent the selected powers and their translates. The sum of the squared maximal minors is $\det(I+AA^{\mathsf T})\ge e^{2tH}$ by the exterior power bound. Some minor has modulus at least $2^{-m}e^{tH}$. Returning to the original basis proves the second inequality.

## Retaining the angular excess at a shorter duration

Let $f(s)$ be the log volume of the first $s$ coefficient shifts of $Q$ and $E(s)=f(s)-sH$. For small positive $H$ put $s=\lfloor m/H\rfloor$. At every $s\le t\le r$ both choices of $F$ satisfy

~~~math
    \boxed{\displaystyle
       \Delta_F(t)\ge
          \left(1-O\left(\frac1{\ln(1/H)}\right)\right)\frac{E(s)}m
                  \gg H^{-1/3}\ln(1/H).}                            \tag{10}
~~~

The interval includes $r$ for all sufficiently large $k$ by the [degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights). In particular, by (9),

~~~math
          \exp\big(c H^{-1/3}\ln(1/H)\big)
          \le\left(\frac{M_r^2}{M_{2r}}\right)^{1/m}
          \ll e^{D_Q/2} .
~~~

For $u=s,2s$ we have $F(u)=f(u)/m+O(\ln(2+u/m))$. Indeed the map taking the initial vector to all $N=m+u$ observations has rows $v_j^{\mathsf T}$ and volume multiplier $e^{f(u)}$ by the [scalar lattice calculation](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-cost-of-the-finite-window-is-logarithmic-per-position). For $M_u$ use Cauchy–Binet with $\binom{N}{m}\le(eN/m)^m$. For the other choice use (4). In the image space the part inside the open unit cube lies in the ball of radius $\sqrt N$, whose volume is at most $(C\sqrt{N/m})^m$. Its volume is at least $(c\sqrt{m/N})^m$ by taking an isotropic Gaussian in that space with coordinate variance $m/N$ in an orthonormal basis. Indeed each ambient coordinate has variance at most $m/N$, so the strip argument gives probability at least $e^{-O(m)}$. Divide by the maximum density.

The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
            E(2s)-E(s)\ll \frac{E(s)+m}{\ln(s/m)}+m .
~~~

Here the auxiliary maximum in that comparison differs from $E$ by at most $m/2$ and bounds half its energy term from above. By the [angular estimate (5)](short-trajectories-at-small-measure.md#the-angular-contribution-at-every-width), $E(s)/m\gg H^{-1/3}\ln(1/H)$. Consequently $2F(s)-F(2s)$ retains the displayed fraction of $E(s)/m$, since the linear terms cancel and the logarithmic errors fit in the allowed loss. Equation (8) now proves (10).
