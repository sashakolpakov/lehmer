# The energy of a ball inside an exponential sum band

## A construction at a fixed unit

Fix a nontorsion algebraic unit $\theta$ of degree $d$ and log Mahler measure $0<H<\ln 2$. Take $n=\lceil\log_2 p\rceil$ and any reduction $x$ of $\theta$ modulo $p$, meaning that its minimal polynomial vanishes at $x$. Write

~~~math
       T(u)=\sum_{j=0}^{n-1}\exp(2\pi\mathrm i u x^j/p),\qquad
       \mathcal E(B)=\#\{(a,b,c,e)\in B^4:a+b=c+e\}.
~~~

Given fixed $0<\alpha<\beta<1$, there exist sets $B\subseteq\mathbb F_p$ such that

~~~math
 \boxed{\begin{aligned}
  \alpha n&\le \Re T(hu)\le |T(hu)|\le\beta n
               &&(u\in B,\ 1\le h\le n^{1/4},\ h\in\mathbb Z),
  \\ \ln(p/|B|)&=(\alpha H+o(1))n,
  \\ \frac{\mathcal E(B)}{|B|^3}&=c_d+o(1),&&
   c_d\sim \frac{4\sqrt6}{3\sqrt{\pi d}}\left(\frac4{3\sqrt3}\right)^d .
 \end{aligned}}                                                       \tag{1}
~~~

Here $c_d$ is the exact normalized additive energy of a Euclidean unit ball, given in (5) below. The terms $o(1)$ tend to zero in $p$ at the fixed unit, uniformly in the reducing root. The asymptotic for $c_d$ is a separate limit as $d\to\infty$. The construction includes primes of even bit length with reductions of order greater than $p^{1/3}$, which exist at every sufficiently large even bit length by the [reduction estimate](the-degree-and-measure-forced-by-one-large-sampling-probability.md#reductions-with-growing-degree).

Thus for subsets of the [single band](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#addition-within-a-single-band), the logarithm of the reciprocal normalized energy can be linear in the degree even when the ambient bit length is arbitrarily large. The construction controls the cardinality and energy of the same subset. To pass to the **entire** band $\mathcal A$ by inclusion costs a factor $(|B|/|\mathcal A|)^3$ in the normalized energy lower bound. The construction does not bound that ratio from below by a positive constant.

## A ball of frequencies with a prescribed initial segment

Use the [trace-dual construction](../2026-12-12/which-short-relations-and-arithmetic-progressions-a-large-phase-ball-forces.md#the-rank-of-the-progressions-inside-the-ball). Put $O=\mathbb Z[\theta]$ and let $I$ be the kernel of reduction onto $\mathbb F_p$. In the real embedding space of $\mathbb Q(\theta)$ use real coordinates at real embeddings and real and imaginary parts at one embedding of each complex pair. Write $O^\vee,I^\vee$ for the duals under the trace pairing. In coordinates $`\mathop{\mathrm{Tr}}(cz)=c\cdot Jz`$ with $J$ equal to one at each real place and $`\mathop{\mathrm{diag}}(2,-2)`$ at each complex place.

For $c\in I^\vee$ let $u(c)$ be the unique residue satisfying

~~~math
        \mathop{\mathrm{Tr}}(cz)\equiv u(c)\overline z/p\pmod1
                                    \qquad(z\in O)
~~~

with $\overline z$ the reduction. Indeed this trace gives an additive character of $O/I$. The kernel of the map $c\mapsto u(c)$ is $O^\vee$, of index $p$ in $I^\vee$.

Set $w=\lceil\alpha n+n^{2/3}\rceil$. Let $D$ act diagonally by the factors $n\max(1,|\sigma\theta|^w)$, using the same factor on each real coordinate of a complex place. Let $Q$ be the Euclidean unit ball in $\mathbb R^d$ and put

~~~math
 \Lambda=D I^\vee,\qquad
 \delta=\det\Lambda=\frac{\det(O^\vee)n^d e^{wH}}p,\qquad
 B_0=\{u(c):Dc\in\Lambda\cap Q\}.
~~~

Here determinants mean covolumes. For $Dc\in Q$,

~~~math
              |\mathop{\mathrm{Tr}}(c\theta^j)|\le d/n\qquad(0\le j\lt w).
~~~

For all large $n$ the map to $B_0$ is injective and preserves and reflects pair-sum equalities. Indeed if a difference of two pair sums represents zero, its first $d$ trace readings are integers of absolute value at most $4d/n<1$. Nondegeneracy of the trace pairing on the power basis forces the difference to vanish. The proof of injectivity uses the same argument for a single difference.

## Cancellation after the initial segment

The Euclidean dual lattice is $`\Lambda^*=D^{-1}JI`$. For $z\in O$ equal to zero or to $h(\theta^i-\theta^j)$ with $0\le i,j<n$ and $1\le h\le n^{1/4}$, there is a fixed $\eta>0$ such that

~~~math
         \|D^{-1}J(a-z)\|>e^{\eta n}
                        \qquad(0\ne a\in I) .                         \tag{2}
~~~

In fact a violation gives $|\sigma a|\le 4n e^{\eta n}\max(1,|\sigma\theta|^n)$ at each embedding. Thus $|N(a)|\le(4n)^d e^{(d\eta+H)n}<p$ for $\eta$ small enough. But multiplication by $a$ on $O$ has image in $I$, so $p$ divides this nonzero norm.

For a smooth compactly supported function $\psi$ on $\mathbb R^d$ use $`\widehat\psi(y)=\int\psi(v)e^{-2\pi\mathrm i v\cdot y}\,dv`$. Poisson summation gives, for every fixed $A>0$,

~~~math
 \delta\sum_{c\in I^\vee}\psi(Dc)e^{2\pi\mathrm i\mathop{\mathrm{Tr}}(cz)}
       =\widehat\psi(-D^{-1}Jz)+O_{\psi,A,\theta}(e^{-A n}).           \tag{3}
~~~

Indeed the remaining terms are at $D^{-1}J(a-z)$ for $0\ne a\in I$. They have the separation in (2) by taking differences and applying (2) at $z=0$. Packing in dyadic annuli from radius $e^{\eta n}$ and rapid Fourier decay give the error. At $z=0$ this proves convergence of $\delta$ times the counting measure of $\Lambda$ to Lebesgue measure on bounded sets with boundary of measure zero, by smooth approximation. The same argument works for fixed Cartesian powers of the lattice. In particular $|B_0|\sim |Q|/\delta$, where $|Q|$ denotes volume.

Choose an embedding with $\lambda=|\sigma\theta|>1$. Put $l=w+\lceil C_\theta\ln n\rceil$ with $C_\theta$ large enough. For $l\le j<i<n$ and $z=h(\theta^i-\theta^j)$ as above,

~~~math
         \|D^{-1}Jz\|\ge(1-\lambda^{-1})\lambda^{i-w}/n\ge n^3.
~~~

Take a nonnegative smooth compactly supported $\psi$ majorizing the indicator of $Q$. Expand the tail square with this weight and apply (3). The diagonal contributes $O_\theta(n)$ after multiplying by $\delta$, and each off-diagonal term is $O_\theta(n^{-3})$. It follows uniformly for every indicated $h$ that

~~~math
     \frac1{|B_0|}\sum_{u\in B_0}
        \left|\sum_{i=l}^{n-1}e^{2\pi\mathrm i h u x^i/p}\right|^2
                     \ll_\theta n .                                 \tag{4}
~~~

Keep in $B$ the points for which the tail has modulus at most $n^{2/3}/2$ for every $h$. The excluded fraction is $O_\theta(n^{1/4-1/3})=o(1)$ by (4). The first $w$ terms have sum within $2\pi d h w/n$ of $w$, and the intervening segment costs $O_\theta(\ln n)$. Hence $|T(hu)-w|<3n^{2/3}/4$ eventually for all the retained points. This proves the first line of (1) and gives

~~~math
             |B|\sim \frac{|Q|}{\det(O^\vee)}\,p n^{-d}e^{-wH}.
~~~

## The limiting energy

By the pair-sum identification, $\mathcal E(B_0)$ counts triples $a,b,c\in\Lambda\cap Q$ with $a+b-c\in Q$. This region in $\mathbb R^{3d}$ is bounded with boundary of measure zero. The counting limit after (3) gives

~~~math
        \lim_{p\to\infty}\frac{\mathcal E(B_0)}{|B_0|^3}
       = c_d
       = \frac1{|Q|^3}\int_{\mathbb R^d}|Q\cap(v+Q)|^2\,dv .          \tag{5}
~~~

Deleting $o(|B_0|)$ points discards at most $o(|B_0|^3)$ quadruples, since fixing any one coordinate leaves at most $|B_0|^2$ choices. Thus (5) holds for $B$ too.

Write $\omega_j$ for the volume of the Euclidean unit ball in dimension $j$. At separation $r\in[0,2]$ the relative intersection volume equals

~~~math
      f_d(r)=\frac{2\omega_{d-1}}{\omega_d}
                       \int_{r/2}^1(1-t^2)^{(d-1)/2}\,dt,\qquad
      c_d=d\int_0^2 r^{d-1} f_d(r)^2\,dr.
~~~

For $1/2\le r<2$ integrate by parts using the derivative of $(1-t^2)^{(d+1)/2}$. The integral in $f_d$ equals its endpoint term $2(1-r^2/4)^{(d+1)/2}/(r(d+1))$ minus a remainder bounded by $16/(d+1)$ times the original integral, since $t\ge1/4$. Using $\omega_{d-1}/\omega_d\sim\sqrt{d/(2\pi)}$ by Stirling's formula, and bounding the contribution of $0\le r<1/2$ by $2^{-d}$, gives

~~~math
      c_d=O(2^{-d})+\left(\frac8\pi+o(1)\right)
            \int_{1/2}^2 [r(1-r^2/4)]^d \frac{1-r^2/4}{r^3}\,dr .
~~~

The bracket has its unique maximum $4/(3\sqrt3)$ at $2/\sqrt3$. There its logarithm has second derivative $-9/4$, and the other factor equals $\sqrt3/4$. Laplace's method thus supplies the Gaussian factor $\sqrt{8\pi/(9d)}$, giving (1).

## The whole band at a growing number of multiples

For integers $L\to\infty$ with $L\le n^{1/4}$, let $\mathcal A_L$ impose the modulus band $\alpha n\le |T(hu)|\le\beta n$ at every $1\le h\le L$. Alternatively impose the same bounds on the real part, or both restrictions. Then

~~~math
 \boxed{\begin{aligned}
      \ln(p/|\mathcal A_L|)&=\alpha Hn+O_{\theta,\alpha,\beta}(n\varepsilon_L),
      \\ \frac{\mathcal E(\mathcal A_L)}{|\mathcal A_L|^3}
              &\ge \exp(-O_{\theta,\alpha,\beta}(n\varepsilon_L)),
          \qquad \varepsilon_L=\frac{\ln\ln L}{(\ln L)^{1/(d+1)}} .
 \end{aligned}}                                                       \tag{6}
~~~

In particular, for these simultaneous tests the energy of the entire band has no power saving in its density, even at a fixed unit. The restriction $L\to\infty$ is important. Passing to a single multiple would require a different upper count.

### Concentration in a few arcs

It suffices to upper bound the number of frequencies satisfying $|T(hu)|\ge\alpha n$ at all the indicated multiples. Fix one such $u$ and put $y_j=u x^j/p$ modulo one. Set

~~~math
           \rho=L^{-1/2},\qquad
           m=\left\lfloor b_\theta(\ln L)^{1/(d+1)}\right\rfloor
~~~

with $b_\theta>0$ sufficiently small. The fraction of ordered pairs of positions with $`\|y_i-y_j\|\le\rho`$ is at least $\alpha^2-O(1/L)$, writing $`\|\cdot\|`$ for distance to the nearest integer. Indeed the average of

~~~math
                \left|\frac1{L+1}\sum_{h=0}^L
                           e^{2\pi\mathrm i h(y_i-y_j)}\right|^2
~~~

over the pairs is at least $\alpha^2$ by expansion. The expression is at most one everywhere and $O(1/L)$ outside the prescribed range by geometric summation.

Call a position heavy if at least $n/m$ of the phases lie within $\rho$ of its phase. Close pairs with either endpoint outside the heavy positions account for at most $2/m$ of all pairs. Hence at least $(\alpha-O_\alpha(1/m))n$ positions are heavy. Take a maximal subset of their phases with pairwise distances greater than $2\rho$. The radius-$`\rho`$ neighborhoods are disjoint, so there are at most $m$ centers. Every heavy phase is within $2\rho$ of a center. Record the centers rounded to a mesh of width at most $\rho$ with $\lceil1/\rho\rceil$ cells.

### Local rational spans

Split the positions into consecutive blocks of length $m$, shortening the last if needed. In a block starting at $a$, choose a rational basis among the $\theta^j$ at heavy sites $a+j$ for their span, and record its indices and the index of a nearby rounded center for each basis phase. Use the empty basis in an empty span. Enlarge the sites in this block to all $a+j$ in it with $\theta^j$ in that span. The union $J$ of enlarged sites is determined by the record and contains all heavy positions. The number of records is at most

~~~math
             \exp\big(O_\theta(m\ln L+(n/m)\ln m)\big)
                         =\exp\big(O_\theta(n\varepsilon_L)\big).
~~~

Indeed there are at most $d$ indices per block and at most $m$ choices of center label per index.

There is a **single** positive integer $D_m\le L^{1/8}$ such that in every possible block and basis each $D_m\theta^j$ for an enlarged site is an integer combination of the local basis, with each coefficient of magnitude at most $L^{1/4}$. In the integral power basis of $O$, all the vectors through position $m-1$ have coordinates of size $\exp(O_\theta(m))$ by iterating multiplication by $\theta$. For each possible nonempty independent sublist select one nonzero maximal minor and take the product of their absolute values as $D_m$. There are $O_\theta(m^d)$ sublists, so $\ln D_m=O_\theta(m^{d+1})\le(\ln L)/8$ by the choice of $b_\theta$. Cramer's rule gives the asserted coefficients since its numerators are $\exp(O_\theta(m))$.

Within a record class, subtract one fixed frequency $u_0$ and multiply by $D_m$. The resulting residues $v=D_m(u-u_0)$ are distinct since $D_m<p$. Each recorded basis phase before multiplication differs from its counterpart by at most $6\rho$. Multiplying the local identities by $\theta^a$ and reducing shows that on the enlarged sites

~~~math
                  \|v x^i/p\|\le 6d L^{-1/4}
                            \qquad(i\in J).                           \tag{7}
~~~

### Counting a record class

Use digits $0,\ldots,q-1$ on $J$ with $q=\lfloor L^{1/8}\rfloor$ and let $V$ be their set of sums modulo $p$. These digits give exactly the same partitions at $\theta$ and at $x$. Indeed a nonzero difference at $\theta$ that vanishes modulo $p$ has norm divisible by $p$, but of magnitude at most $(nq)^d e^{nH}<p$ eventually. Every relation lattice of rank $j$ at $\theta$ has covolume at least $e^{jH}$. Order an integral echelon basis by increasing highest position, and orthogonalize in that order in the coefficient space with unused sites padded by zero. Each residual remains divisible over the reals by the minimal polynomial and has unchanged nonzero integral leading coefficient. Its Euclidean norm is at least its Mahler measure by Jensen and Parseval. The [alphabet estimate (6)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-error-for-smaller-alphabets) with parameter $t=e^H$ therefore gives

~~~math
             \ln|V|\ge H|J|-O_\theta(n e^{-c_\theta q})
                        \ge\alpha H n-O_{\theta,\alpha}(n\varepsilon_L).
~~~

Take the prime Fourier matrix with rows on the distinct residues $v$ in (7) and columns on $V$. Choose one digit representation per column. Its entries are exponentials of $\mathrm i$ times real phases of magnitude $O_\theta(nL^{-1/8})$, each phase linear in the centered representatives of $v x^i/p$. As in the [Fourier rank argument](all-integer-alphabets-from-the-half-bit-deficit.md#converting-the-phases-to-a-support-bound), truncate at degree $s=\lceil C_\theta nL^{-1/8}\rceil$. The pointwise error is at most $1/2$ for sufficiently large $C_\theta$ by the Taylor remainder. The rank is at most $\binom{n+s}s$ by counting monomials, with log at most $O_\theta(n L^{-1/8}\ln L)$. Projecting onto the approximate column space keeps at least three quarters of the original squared Frobenius norm, while the squared operator norm is at most $p$. Thus the class size is at most

~~~math
       \frac{4p}{3|V|}\binom{n+s}s
                \le p\exp\big(-\alpha H n+O_{\theta,\alpha}(n\varepsilon_L)\big).
~~~

Summing over records proves the desired upper count. The set $B$ already constructed gives the lower count with logarithmic error $O_\theta(n^{2/3}+\ln n)$. Thus $|B|/|\mathcal A_L|\ge\exp(-O_{\theta,\alpha,\beta}(n\varepsilon_L))$. Applying (1) and inclusion proves the energy bound in (6).
