# Locating an annular eigenvalue excess from ordinary subset-sum growth

For a nonzero mark $x$ in a prime field, let $A_w$ be the ordinary subset sums of $1,x,\ldots,x^{w-1}$, including zero. Write $Y_w=|A_w|$ and $s_w=(\log Y_w)/w$. On the nonzero vertices of $A_w$ take the symmetric walk by $x$ and $x^{-1}$, with weight $1/2$ per step and killing on exit. Denote by $B_w(m)$ the number of its eigenvalues, with multiplicity, whose angle $\theta=\arccos\lambda$ satisfies
```math
                     \frac{\pi}{2m}<\theta\le\frac{\pi}{m}.
```
At dyadic $m$ these intervals are disjoint. We also use the same definitions for an infinite-order algebraic unit in characteristic zero. Throughout the finite estimates below assume the multiplicative order is greater than two and at least $2m$ at each tested $m$. In particular this holds at every sufficiently large prime with $n=\lfloor\log_2 p\rfloor$ and $`\mathop{\mathrm{ord}}_p(x)>p^{1/3}`$.

## An angular annulus on the ordinary graph

For $m\ge2$ and $w\ge m$,
```math
                 B_w(m)\ge\frac{Y_{w-m+2}-1}{4m}.
```
A nonzero endpoint of width $w-m+2$ starts a run of $m-1$ vertices at width $w$. On a path of $l$ vertices the annular count is $\lfloor t\rfloor-\lfloor t/2\rfloor$, where $t=(l+1)/m$. When there are starts, $l\ge m-1$, and the count is at least $t/4\ge(l-m+2)/(4m)$. A complete cycle of length $l$ has count $2(\lfloor t\rfloor-\lfloor t/2\rfloor)$, now with $t=l/(2m)\ge1$. This is at least $l/(4m)$ and the cycle contributes $l$ starts. Summing proves the inequality. In characteristic zero all components are paths.

More generally at the threshold $\pi/a$, $a\ge2$ integral, at least one third of all eigenvalues with $0\le\theta\le\pi/a$ lie in the outer half $\pi/(2a)<\theta\le\pi/a$, provided each complete cycle has length at least $2a$. On a path the outer half contains at least half the count, by the floor formulas. On a cycle put $t=l/(2a)$ and $b=\lfloor t\rfloor\ge1$. The outer count is at least $b$ while the total is $2b+1$. Thus the same comparison holds for the threshold $a=\lfloor n/2\rfloor+1$ used in the natural-width square-root criterion. [Natural-width criterion](the-square-root-eigenvalue-count-on-the-ordinary-binary-endpoints.md)

## Locating the excess in one of the disjoint angular intervals

Fix $2\le L\le n/2$. Put $J=\lfloor\log_2(n/L)\rfloor$, $t=2^J L$ and $\Delta=s_L-s_t$. If $\Delta>0$, there is a width $m=2^j L$, $0\le j<J$, such that
```math
      B_{2m}(m)\ \ge\ \frac{\sqrt{Y_{2m}}}{8m}
                 \exp\!\left(\frac{6\Delta}{\pi^2}\,
                                      \frac{m}{(j+1)^2}\right).
```
The same lower bound holds for $B_n(m)$ on the single width-$`n`$ graph at that same $m$, retaining the local normalization $\sqrt{Y_{2m}}$. In particular one may replace $\Delta$ by $s_L-2s_n$ whenever that is positive, since $n/2<t\le n$.

Indeed $Y_{2m}\le Y_m^2$, and the exact drop is
```math
        m(s_m-s_{2m})=\log\frac{Y_m}{\sqrt{Y_{2m}}}.
```
The $J$ nonnegative drops telescope to $\Delta$. Since $\sum_{i\ge1}i^{-2}=\pi^2/6$, one of the drops is at least $6\Delta/(\pi^2(j+1)^2)$. For each $w\ge2m$, the annular count above is at least $Y_m/(8m)$. This proves both statements. More generally any positive budget of weights with sum at most one can replace $6/(\pi^2(j+1)^2)$. This finite sum needs no limiting spectral measure.

## Two choices of the starting width

First take the natural prime width $n$ and any sufficiently large $L\le\sqrt n$. Put $f(u)=(\log\log(u+e^e)/\log(u+e^e))^3$. There is an absolute $c>0$ for which either $s_n\ge c f(L)$ or the displayed annular excess occurs with $\Delta\ge c f(L)$. The input is the degree-dependent prefix bound $s_L\gg f(L)$ at every high-order prime in this range. Briefly, if the prefix collides, trim a signed relation of degree below $L$ to obtain a monic polynomial with unit constant term, and choose an irreducible factor vanishing modulo $p$ at the mark. Its degree is below $L$, its measure is at most $\sqrt L$, and the order condition excludes cyclotomic factors at the mark. Every width-$`L`$ binary comparison lifts at its root by the integral norm test, since the log norm of a nonzero difference is $O(L\log(2L))<\log p$. The ordinary support estimate at the root followed by Dobrowolski gives the prefix bound. In the collision-free case $s_L=\log 2$. [Prefix estimate and its hypotheses](how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md#how-far-the-finite-dichotomy-reaches-uniformly) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

Second, let $\beta$ be an infinite-order algebraic unit of degree $d\ge2$ with $H=\log M(\beta)\le(\log2)/4$. A fixed absolute $C$ suffices to find $m=2^j d$ with
```math
      d\le m\le C d\log(2d),\qquad
      B_{2m}(m)\ \ge\ \frac{\sqrt{Y_{2m}}}{8m}
            \exp\!\left(\frac{3\log2}{\pi^2}\,
                                 \frac{m}{(j+1)^2}\right).
```
Indeed $Y_d=2^d$ by linear independence. At width $v$ the absolute value of each conjugate at an ordinary endpoint is at most $v\max(1,|\rho|)^v$. Partition each real coordinate of the Minkowski embedding into intervals of length $1/2$, including both coordinates at the complex places. Endpoints in one cell have all conjugate differences of absolute value less than one and hence coincide by the integral norm. The number of cells gives $\log Y_v\le vH+d\log(C_0v)$ with an absolute $C_0$. Select the first dyadic multiple $t$ of $d$ above $C_1 d\log(2d)$. For sufficiently large absolute $C_1$ one has $d\log(C_0t)/t\le(\log2)/4$, hence $s_d-s_t\ge(\log2)/2$. Apply the dyadic bound with $L=d$, $n=t$.

These estimates locate an annulus at a measured intermediate width. The natural-width Lehmer criterion requires an excess at its specified half-width, or a uniform positive lower bound for $s_n$. The selected $2m$ can be much smaller than $n$ and $\sqrt{Y_{2m}}$ can be much smaller than $\sqrt{Y_n}$.

## A sharper location from the discriminant of the power basis

Write $P$ for the minimal polynomial and $`D_P=|\mathop{\mathrm{disc}}P|^{1/d}`$. The interval for the preceding degree-$`d`$ result improves to
```math
                  d\le m\le C d\big(1+\log^+(d/D_P)\big).
```
In particular if $D_P\ge c d$ with fixed $c>0$, the annular excess occurs at a width comparable to $d$, with a fixed positive exponential rate in $m$ depending only on $c$.

To prove it, let $V$ be the real $d$ by $v$ matrix of the first $v\ge d$ power columns in the Minkowski embedding, using real and imaginary coordinates at complex places. The first $d$ columns span a fundamental parallelepiped of the order $\mathbb Z[\beta]$, of volume $`2^{-r_2}|\mathop{\mathrm{disc}}P|^{1/2}`$, where $r_2$ counts complex pairs. Center the binary cube at the origin and add a centered fundamental cell to each translated endpoint. The interiors are disjoint, and the union lies in $V[-1,1]^v$, since each of the first $d$ coefficients has absolute value at most one after adding the cell. Its volume is bounded by that of the image of the Euclidean ball of radius $\sqrt v$. This image has volume $`v^{d/2}\mathop{\mathrm{vol}}(B_2^d)\sqrt{\det(VV^{\mathsf T})}`$. Each row norm is at most $\sqrt v\max(1,|\rho|)^{v-1}$ for its conjugate $\rho$. Hadamard's inequality and $`\mathop{\mathrm{vol}}(B_2^d)\le(C_2/\sqrt d)^d`$ yield
```math
              Y_v\le \frac{e^{(v-1)H}}{|\mathop{\mathrm{disc}}P|^{1/2}}
                          \left(\frac{C_3v}{\sqrt d}\right)^d .
```
Thus $s_v\le H+(d/v)(\log(C_3v/d)+\tfrac12\log(d/D_P))$. The first dyadic multiple $t$ of $d$ above $C_4d(1+\log^+(d/D_P))$ has $s_t\le(\log2)/2$ for a sufficiently large absolute $C_4$. The same telescoping proof applies.

For an irreducible radical substitution $P(T^q)$ of a unit polynomial, the degree and the quantity $D_P$ are both multiplied by $q$. Indeed the derivative is $qT^{q-1}P'(T^q)$ and the product of the absolute values of all roots is one. The resultant formula gives $`|\mathop{\mathrm{disc}}(P(T^q))|=q^{qd}|\mathop{\mathrm{disc}}P|^q`$. The ratio controlling this width bound is therefore constant along full-degree radical extensions of each fixed unit.

The same ratio $d/D_P$ occurs in Matveev's refinement of Dobrowolski's bound. In the version quoted in Smyth's survey, the hypothesis is $[\mathbb Q(\beta^p):\mathbb Q]=d$ for every prime $p$. For such units tending to measure one, $d/D_P$ must tend to infinity. The annular location estimate above uses no hypothesis on the degrees of powers. [Smyth's survey, equation (34)](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=15)

## A relation on sparse sites forces excess at a prescribed width

Suppose there is a signed relation at the mark (or native unit) supported on $s$ sites in an interval of diameter $D$; use the difference of its greatest and least index for the diameter. At every width $v>D$, independently of all spacing and sign choices,
```math
                       Y_v\le 2^v\exp\!\left(-\frac{v-D}{16\,2^s}\right).
```
Here translation fits $v-D$ copies of the support into the available sites. At width $v=2m$, if the first $m$ sites have $2^m$ distinct sums, our angular annulus at precisely $m$ satisfies
```math
             \frac{B_{2m}(m)}{\sqrt{Y_{2m}}}\ge
               \frac{1}{8m}\exp\!\left(\frac{2m-D}{32\,2^s}\right).
```
This applies in particular with $m=d$ at an algebraic unit of degree $d$. For $2m-D\ge\epsilon m$ and fixed $s$ it gives an exponential excess at the specified scale.

To prove the word count, take the least binary word in lexicographic order for each endpoint. Of the two complementary patterns prescribed by the signs on the support $S$, the lexicographically larger can never occur in a chosen representative. Switching just those bits to the other pattern preserves the endpoint and decreases the word. This holds on every translate. In a fair independent word let $I_i$ indicate the forbidden pattern on translate $S+i$. The mean number of occurrences is $\mu=(v-D)2^{-s}$. Intersecting supports form a dependency graph for these indicators, valid for arbitrary signs.

Write $t_h=|S\cap(S+h)|$ for $h>0$. The following uniform overlap estimate controls all translations at once:
```math
                   \sum_{h>0}(2^{t_h}-1)\le 2^s-s-1 .
```
Indeed a positive shift $h$ and a nonempty $T\subseteq S$ satisfying $T+h\subseteq S$ determine the subset $`\{\min T\}\cup(T+h)`$ of $S$. Its two least elements determine $h$ by subtraction and then the rest recovers $T$. Thus the map is injective into the subsets of size at least two.

Each vertex has at most $s(s-1)$ neighbors, so the maximum sum of neighbor means is $\delta\le s(s-1)2^{-s}\le1$. The joint probability at an overlapping positive shift $h$ is at most $2^{-2s+t_h}$, including incompatible signs. The sum $\Delta'$ of joint probabilities over unordered neighboring pairs is consequently at most $2\mu$, using $2^{t_h}\le2(2^{t_h}-1)$ whenever $t_h>0$. The dependency-graph form of Suen's inequality bounds the zero-occurrence probability by $\exp(-\min(\mu^2/(8\Delta'),\mu/(6\delta),\mu/2))\le e^{-\mu/16}$, with zero denominators omitted. Multiplying by $2^v$ bounds the number of canonical words. The annular claim follows from $B_{2m}(m)\ge Y_m/(8m)$. [Suen's inequality, Theorem 30.15 in Frieze and Karoński](https://www.math.cmu.edu/~af1p/BOOK.pdf#page=639)

[Exact rational-angle checks on prime-field graphs](verify_ordinary_angular_annuli.py)
