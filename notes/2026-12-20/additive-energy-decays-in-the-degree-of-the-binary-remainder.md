# Additive energy decays in the degree of the binary remainder

For an odd prime $p$ let $n=\lceil\log_2p\rceil$ and let $x$ have order at least $n$. Put

~~~math
      S=\left\{\sum_{i=0}^{n-1}b_i x^i:b_i\in\{0,1\}\right\},
      \qquad s=|S|,\qquad
      T_y=\frac1{s^3}\#\{(a,b,c,d)\in S^4:a-b=y(c-d)\}
                \quad(y\in\mathbb F_p^\times).
~~~

Each value of $S$ counts once. The [off-diagonal energies of slopes](the-critical-moment-of-ratios-of-binary-differences.md#one-equation-in-the-prime-field) are $c_y=T_y-1/s$.

## Uniform bound at a single prime

Assume $s^{68}\le2^n$. There are a monic integer polynomial $F$ of degree $1\le f\le n/40$ and a nontorsion algebraic unit $\beta$ of degree $d\le f$, with $F(\beta)=0$ and $\beta$ reducing to $x$, such that

~~~math
   \boxed{\begin{aligned}
           n\ln M(\beta)+0.38 f&\le\ln s,
       \\ T_y&\le T_1\le e^{-\kappa f}
                        &&\text{for every }y\ne0,
       \\ \kappa&=\tfrac12\ln(8/7)-\tfrac{31}{10000}>\tfrac1{16}.
   \end{aligned}}                                                        \tag{1}
~~~

Here $M$ is Mahler measure. This is a finite estimate for the full set. The [asymptotic subset theorem](../2026-12-17/additive-doubling-of-large-subsets-at-every-prime-by-a-degree-preserving-stride.md) also treats arbitrary large subsets. The proof here uses the entire binary cube on the first $f$ positions, with an explicit energy loss in each direction.

For any $L\ge1$, if just one $T_y\ge1/L$, then $f\le(\ln L)/\kappa\le16\ln L$. The same conclusion follows from $|S+yS|\le Ls$ by Cauchy–Schwarz on the representation counts. To include inputs above the cutoff, let $H_j$ be the least log measure of a nontorsion algebraic unit of degree $j$ and measure at most two. Use infinity for an empty list or minimum. At **every** eligible input with one of these energy or doubling bounds,

~~~math
     \boxed{\displaystyle
     \frac{\ln s}n\ge\min\left\{\frac{\ln2}{68},\quad
       \min_{1\le j\le (\ln L)/\kappa}
                    \left(H_j+\frac{0.38j}{n}\right)\right\}.}          \tag{2}
~~~

Indeed (1) gives this at $j=d$ below the cutoff and the other case is immediate. The bound for fixed $L$ is positive uniformly in $n$. The lists are finite since the coefficient of degree $j-i$ in a monic minimal polynomial of measure at most two has absolute value at most $2\binom ji$. Kronecker's theorem gives positivity of each finite $H_j$.

Under the cutoff, put $Z(u)=\sum_{y\ne0}c_y^{2+u}$ for $u\ge0$. Equation (1) gives

~~~math
        \#\{y\ne0:c_y\ge1/L\}=0\quad (1\le L\le e^{\kappa f}),
    \qquad Z(u+t)\le e^{-\kappa f t}Z(u)\quad(t\ge0).                  \tag{3}
~~~

The strict loss of $1/s$ in $c_y$ covers the endpoint of the first statement. These bounds allow $f$ to grow when the normalized energies vanish. They leave open whether the critical moment $Z(0)$ can have logarithmic order throughout a fixed small rate interval.

## An energy inequality on parallel lines

For a finitely supported nonnegative function $g$ on an abelian group $G$ write

~~~math
     \mathcal E(g)=\sum_{a+b=c+d}g(a)g(b)g(c)g(d),
          \qquad \mathcal E(A)=\mathcal E(\mathbf1_A).
~~~

Let $v_1,\ldots,v_r$ generate a free abelian subgroup of rank $r$. They need not be coordinate vectors or generate the whole group. Let $\mu$ be a finitely supported probability on $G$. Suppose that in each direction $i$ and for each $u\in G$,

~~~math
         \mu(u)\le\lambda_i\sum_{k\in\mathbb Z}\mu(u+kv_i),
                             \qquad 0\le\lambda_i\le1 .
~~~

Then

~~~math
    \boxed{\displaystyle
        \mathcal E(\mu^{3/4})\le
                         \prod_{i=1}^r\sqrt{\frac{5+\lambda_i^2}{6}}.}  \tag{4}
~~~

In particular, if every nonempty intersection of $A$ with a line parallel to any of these directions contains at least two points, apply (4) to the uniform law to get

~~~math
                      \mathcal E(A)\le (7/8)^{r/2}|A|^3 .               \tag{5}
~~~

This condition holds for any union of translates of the binary cube on the $v_i$, since toggling one bit gives a second point. Overlap between translates is unrestricted. The free subgroup hypothesis matters. A uniform law on a finite subgroup has normalized energy one. We apply (5) in the additive group of the integer remainder ring before reducing modulo $p$.

### A strict one-dimensional inequality

First let $\mu$ be a probability on $\mathbb Z$ with finite support and largest mass at most $\lambda$. On the set $a+b=c+d$ define four probability laws $Q_i$ by sampling all coordinates except the $`i`$th independently from $\mu$, and solving for the remaining one. The same construction works on any abelian group and gives the ordinary bound

~~~math
          \mathcal E(\mu^{3/4})=\sum (Q_1 Q_2 Q_3 Q_4)^{1/4}\le 1
~~~

by Hölder. On the integers use Cauchy–Schwarz to bound the sum by the geometric mean of $\sum\sqrt{Q_1Q_3}$ and $\sum\sqrt{Q_2Q_4}$. These two affinities are equal by symmetry. In the first one, conditioning on $b,d$ gives

~~~math
          \sum\sqrt{Q_1Q_3}
            =\mathbb E_{b,d}\sum_a\sqrt{\mu(a)\mu(a+b-d)},
~~~

where $b,d$ are independent with law $\mu$.

For probabilities $P,Q$ write $V=\tfrac12\sum|P-Q|$ and $A=\sum\sqrt{PQ}$. Cauchy–Schwarz applied to the product of the sum and difference of the square roots gives $V^2\le1-A^2$. Thus by concavity of the square root, for $V_{b,d}$ the total variation distance between the two translates in the display,

~~~math
           \mathcal E(\mu^{3/4})\le\sqrt{1-\mathbb E V_{b,d}^2}.
~~~

Put $F(j)=\sum_{i<j}\mu(i)+\mu(j)/2$. Testing the two translates against the indicator of $a<d$ plus half the indicator of $a=d$ gives $V_{b,d}\ge|F(b)-F(d)|$. For an independent uniform $U$ on $[0,1]$, the random variable $F(b)+(U-1/2)\mu(b)$ is uniform on $[0,1]$, by partition into intervals of lengths $\mu(j)$. Hence

~~~math
           \mathbb E V_{b,d}^2\ge2\mathop{\mathrm{Var}} F(b)
                  =\frac{1-\sum_j\mu(j)^3}{6}\ge\frac{1-\lambda^2}{6}.
~~~

This proves the factor in (4) for a single integer line.

### Passing through the directions

On four lines identified with $\mathbb Z$ let $g_1,\ldots,g_4$ be the restrictions of $\mu^{3/4}$. For any integer $h$, Fourier inversion on the circle and Hölder give

~~~math
       \sum_{a+b-c-d=h}g_1(a)g_2(b)g_3(c)g_4(d)
                       \le\prod_{j=1}^4\mathcal E(g_j)^{1/4}.
~~~

Indeed the Fourier coefficient of $\widehat g_1\widehat g_2\overline{\widehat g_3\widehat g_4}$ is bounded by the product of the four $L^4$ norms, and the fourth power of each norm is its additive energy. If the lines have masses $m_j$ and conditional atom bound $\lambda$, the one-dimensional estimate after normalization bounds this by

~~~math
                  \sqrt{(5+\lambda^2)/6}\ \prod_{j=1}^4 m_j^{3/4}.
~~~

Zero masses give zero contribution.

Group the sum defining $\mathcal E(\mu^{3/4})$ by cosets modulo $\mathbb Z v_1$. Each contributing quadruple of cosets satisfies the additive equation in the quotient. Choosing a representative in each gives one equation with an integer shift $h$ as above. Summing the last bound over the cosets extracts the first factor in (4) and leaves the energy of the $3/4$ power of the quotient probability.

The remaining directions are still free in this quotient. Their conditional atom bounds persist. Indeed sum the original inequality for direction $i>1$ over all points of one coset of $\mathbb Z v_1$. Its translates by $kv_i$ are distinct cosets, so the right side becomes exactly $\lambda_i$ times the corresponding line mass in the quotient. Iterate and apply the ordinary bound one on the last quotient. This proves (4).

## Reduction of pairs of sums

Use the [projection in the one-in-sixty-eight proof](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#adjusting-the-projection) with width $n$ and multiplier $x$. Write $t$ for the final lattice threshold there. It gives the monic polynomial $F$ with $F(x)=0\bmod p$, the nontorsion unit $\beta$ in (1), and the bounds

~~~math
       d\le f\le n/40,\qquad n\ln M(\beta)+0.38f\le\ln s,
       \qquad t\ge9,\qquad \epsilon=200nt e^{-2t}\le f/100 .
~~~

The inequality with $f$ is the [last estimate before passing to the irreducible factor](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#keeping-the-gain-from-overlapping-windows).

Let $R=\mathbb Z[X]/(F)$ and let $C\subseteq R$ be all binary readings on the first $n$ powers of $X$. The map $\psi:R\to\mathbb F_p$ sending $X$ to $x$ maps $C$ onto $S$. Put $\delta=nt e^{-2t}\le f/20000$. We claim that

~~~math
        |C\cap\psi^{-1}(z)|\le e^{9\delta},\qquad
        |(C+C)\cap\psi^{-1}(z)|\le e^{35\delta}
                                    \quad(z\in\mathbb F_p).            \tag{6}
~~~

Here we center the digit cubes in the [projection count for ternary words](../2026-12-19/bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#how-many-remainders-can-one-residue-contain). For $j=1,2$, the set $jC$ consists of the readings with digits $0,\ldots,j$. Pad the words with zeros to the final projection width. Write $P$ for projection off the span of the fitting multiples of $F$, and $\Lambda$ for the modular kernel at this width. Projection separates distinct remainders, since an integral polynomial divisible over the reals by the monic integer $F$ is divisible over the integers. The lattice $J=e^{-t}P\Lambda$ has rank $f$ and every sublattice has covolume at least one in its span, by the minimizing property at threshold $t$.

Subtract the center of the padded cube, with $j/2$ on the first $n$ sites and zero elsewhere. After applying $e^{-t}P$, the words over one residue lie in a single translate of $J$ because their differences belong to $\Lambda$. Their norms are at most $(j/2)\sqrt n e^{-t}$. The [translated Gaussian bound (4)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) at scale $(4\mathrm e t)^{-1/2}$ gives, for every shift $v$,

~~~math
             \sum_{u\in J+v}e^{-4\pi\mathrm e t\|u\|_2^2}
                             \le(1-e^{-2t})^{-f}.
~~~

Thus for every nonempty fiber the log count is at most

~~~math
           \pi\mathrm e j^2\delta-f\ln(1-e^{-2t})
                        \le (\pi\mathrm e j^2+2/9)\delta .
~~~

We used $f\le n$, $t\ge9$ and $-\ln(1-e^{-2t})\le2e^{-2t}$. This proves (6). In particular $|C|\le e^{9\delta}s$.

For $w\in R$ let $r_C(w)$ count ordered pairs from $C$ summing to $w$, and define $r_S(z)$ similarly. Each modular pair admits a lift, so Cauchy–Schwarz and (6) give

~~~math
       r_S(z)^2\le\left(\sum_{\psi w=z}r_C(w)\right)^2
                      \le e^{35\delta}\sum_{\psi w=z}r_C(w)^2 .
~~~

Since $F$ is monic, the first $f$ powers give a free integer basis of $R$ as an additive group. The remaining positions give translations of its binary cube. Summing and using (5),

~~~math
       \mathcal E(S)\le e^{35\delta}\mathcal E(C)
             \le e^{62\delta}(7/8)^{f/2}s^3
             \le e^{-\kappa f}s^3 .
~~~

The claimed numerical bound on $\kappa$ follows from $\ln(1+1/7)\ge1/7-1/98$. Finally let $r(u)$ count ordered pairs in $S$ of difference $u$. Then

~~~math
      s^3 T_y=\sum_u r(u)r(yu)\le\sum_u r(u)^2=\mathcal E(S)=s^3 T_1,
~~~

since multiplication by $y$ permutes the field. This completes (1).
