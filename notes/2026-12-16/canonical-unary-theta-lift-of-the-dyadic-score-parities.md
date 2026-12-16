# The canonical unary theta lift of the dyadic score parities

For each positive integer $m$, let $G_m$ be the minimum of $2^{\deg P}\|P^{[m]}\|_1$ over minimal polynomials of nontorsion algebraic units. The roots of $P^{[m]}$ are the $m$th powers of the roots of $P$, retaining multiplicities, and the coefficient one-norm sums absolute values. The benchmark polynomial is $P_0(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. At the widths $m_h=64\cdot2^h$ let $c_h$ be the least nonnegative residue of $G_{m_h}/1024$ modulo two. If $J$ is the first $h$ at which the benchmark score exceeds $G_{m_h}$, then $c_h=1$ for $h<J$ and $c_h=0$ for $h\ge J$. Under persistence set $J=\infty$. The known initial scores give $J\ge3$. [Score parity and persistence](a-level-eight-modular-function-for-the-dyadic-first-drop.md#the-dyadic-coefficients)

Put $q=e^{2\pi iz}$ for $\operatorname{Im}z>0$ and $X(q)=\sum_{r\ge1,\ r\ {\rm odd}}q^{r^2}$. The parity series $B=\sum_{h\ge0}c_h X^{2^h}$ is defined in $\mathbb F_2[[q]]$. Let $b(z)$ have as each Fourier coefficient the representative zero or one of the corresponding coefficient of $B$, with zero constant term. There is a unique complex constant $c$ such that $b+c$ is a holomorphic modular form of weight $1/2$ on some $\Gamma_1(N)$ with $4\mid N$, using the usual theta multiplier. Its least such level and all its odd Hecke eigenvalues are

| Outcome | $c$ | Least $N$ | Eigenvalue of $T_{\ell^2}$ for every odd prime $\ell$ at this level |
| --- | ---: | ---: | ---: |
| Persistence | $1$ | $8$ | $1+1/\ell$ |
| First drop at $J$ | $0$ | $8\cdot2^J$ | $1+1/\ell$ |

Thus an independent proof of weight-$1/2$ modularity of $b+c$ at any level below $64$ would force the benchmark to persist. More generally modularity at level $N$ restricts a finite first drop to $J\le v_2(N)-3$. All the odd Hecke eigenvalues agree even when the first drop varies. The meromorphic level-eight Catalan lift used for comparisons in characteristic two chooses different characteristic-zero coefficients. [Level-eight Catalan lift](a-level-eight-modular-function-for-the-dyadic-first-drop.md#a-fixed-modular-curve-and-two-cusp-values)

## The integer coefficients and the cusp at zero

Write $\theta(z)=\sum_{r\in\mathbb Z}q^{r^2}$ and $\Theta(z)=(\theta(z)+\theta(2z))/2$. By Frobenius, the support of $X^{2^h}$ consists of $2^h$ times the positive odd squares. These sets are pairwise disjoint. Their union consists of the positive squares and twice the positive squares, and their tail from $h=J$ is the same union dilated by $2^J$. Consequently the exact integral series is
~~~math
 b(z)=
 \begin{cases}
   \Theta(z)-1,&J=\infty,\\
   \Theta(z)-\Theta(Kz),\quad K=2^J,&J<\infty .
 \end{cases}
~~~
The unary theta series $\theta(kz)$ has weight $1/2$ on $\Gamma_0(4k)$ with quadratic character $\chi_k(d)=(k/d)$ relative to the theta multiplier, for $d$ coprime to $4k$. This is the Kronecker symbol. For $k$ a power of two this character is either trivial or the quadratic character modulo eight. At the levels in the table, $4k\mid N$ for every summand and all these characters restrict trivially to $\Gamma_1(N)$. This proves existence and holomorphy at all cusps. [Unary theta levels and characters, Purkait, Chapter 2](https://wrap.warwick.ac.uk/id/eprint/50236/1/WRAP_THESIS_Purkait_2012.pdf#page=27)

For necessity, let $f$ be the indicated theta combination after the displayed choice of $c$. Write $f(z)=\sum_k A_k\theta(kz)$, and $k_*$ for the largest $k$ with nonzero coefficient. Up to a fixed nonzero factor, its weight-$1/2$ transform under inversion is
~~~math
        z^{-1/2} f(-1/z)\ \propto\ \sum_k A_k k^{-1/2}
                                           \theta\big(z/(4k)\big).
~~~
This follows from Poisson summation on each one-dimensional lattice. Its constant term is nonzero. After removing the common factor it is $(1+2^{-1/2})/2$ under persistence and $(1+2^{-1/2})(1-K^{-1/2})/2$ for a drop. Its first positive frequency is $1/(4k_*)$, coming only from $r=\pm1$ at $k=k_*$. [Jacobi inversion](https://dlmf.nist.gov/20.7.E32)

If $f+C$ were modular on $\Gamma_1(N)$ for any $4\mid N$, its transform at zero would change under $z\mapsto z+N$ by a constant multiplier, since the conjugate of this translation under inversion lies in $\Gamma_1(N)$. The nonzero limit at imaginary infinity forces that multiplier to be one, also in the presence of $Cz^{-1/2}$. A holomorphic periodic cusp expansion approaches its constant term exponentially there. The extra term $Cz^{-1/2}$ therefore forces $C=0$. Periodicity then makes $N/(4k_*)$ an integer by the nonzero first frequency. Here $k_*=2$ in the persistent case and $k_*=2K$ otherwise. This proves both uniqueness and divisibility of every permissible level by the least one in the table.

## What a good Hecke operator measures

Use Shimura's Fourier normalization. At an odd prime $\ell$ the weight-$1/2$ operator on a component of character $\chi$ replaces its $n$th coefficient by
~~~math
       a_{\ell^2n}+\ell^{-1}\chi(\ell)
          \left(\frac{n}{\ell}\right)a_n
          +\ell^{-1}\chi(\ell)^2 a_{n/\ell^2}.
~~~
A nonintegral subscript contributes zero. On $\Gamma_1(N)$ the formula acts on the separate character components, so each unary theta summand uses its own $\chi_k$. At $n=kr^2>0$ with $\ell\nmid r$ the middle term is $a_n/\ell$, since $\chi_k(\ell)(n/\ell)=1$. For $\ell\mid r$ the last term supplies $a_n/\ell$ instead. In either case $a_{\ell^2n}=a_n$. Off the square class of $k$, all three terms vanish. More precisely, when $k$ has a square factor, a positive $n$ outside the support could reach it upon multiplication by $\ell^2$ only if $k$ had an $\ell$-factor, which it does not. At $n=0$ the first and last terms give $(1+1/\ell)a_0$. This proves the asserted eigenvalue for every summand. [Half-integral weight Hecke action, Buzzard](https://www.ma.imperial.ac.uk/~buzzard/maths/research/notes/modular_forms_of_half_integral_weight.pdf#page=6)

There is also an obstruction to recovering a drop from an approximate lattice interpretation. For any positive definite integral quadratic form $Q$, multiplication by two injects the vectors of norm $n$ into those of norm $4n$. Thus every nonnegative linear combination of its representation counts, allowing different forms and finite counts at each positive index, satisfies $a_{4n}\ge a_n$. Under persistence the positive coefficients of $b$ have precisely such a representation, from the two unary forms $r^2$ and $2r^2$ with weights $1/2$. At any finite first drop the uniform distance on positive indices to this entire cone is exactly $1/2$. Indeed $b_1=1$ and $b_{4^v}=0$ when $2v\ge J$, so monotonicity forces an error of at least $1/2$ on these indices. Half of the persistent representation gives an error of at most $1/2$ everywhere. An arithmetic construction with uniform error strictly below $1/2$ would prove persistence. Such a construction, or a small-level proof for the unrestricted score series, remains open.

## Which odd-square series are modular

For any bounded complex sequence $w_0,w_1,\ldots$ define
~~~math
    b_w(z)=\sum_{j\ge0}w_j\sum_{u\ge1,\ u\ {\rm odd}} q^{2^ju^2},
    \qquad w_{-2}=w_{-1}=0 .
~~~
A constant can be added to make $b_w$ a holomorphic modular form of weight $1/2$ on some $\Gamma_1(N)$ with $4\mid N$ if and only if $w_j=w_{j-2}$ for all sufficiently large $j$. For a nonzero sequence, put $m=\max\{j\ge0:w_j\ne w_{j-2}\}$ when this set is finite. The permissible levels are exactly the multiples of $4\cdot2^m$. The unique added constant is half the sum of the eventual even and odd values.

For the necessity, at a fixed level $N$ decompose the form into diamond-character components. Only even characters occur, since the weight action uses the theta multiplier. The Serre–Stark basis theorem for each component gives a linear combination of
~~~math
          \sum_{r\in\mathbb Z}\psi(r)q^{tr^2},
                   \qquad 4 f_\psi^2t\mid N ,
~~~
where $\psi$ ranges over even primitive characters with conductor $f_\psi$. The component character on units modulo $N$ is $\psi(\cdot)(t/\cdot)$. In particular the principal primitive character has conductor one and its coefficient at every integer is one. [Serre–Stark basis, Theorem 2.3.4 in Purkait](https://wrap.warwick.ac.uk/id/eprint/50236/1/WRAP_THESIS_Purkait_2012.pdf#page=27)

For each $j$ average the coefficients at indices $2^j u^2$ over positive representatives $u$ of all invertible classes modulo $N$. They are odd. In a contributing basis term $t$ divides both $N/4$ and $2^ju^2$, so $t=2^v$ with $v\le j$ and $j-v$ even. Its coefficient is $2\psi(2^{(j-v)/2})\psi(u)$. The average of $\psi(u)$ vanishes unless $\psi$ is the principal primitive character, by orthogonality and the surjection onto the units modulo its conductor. If $A_v$ is the coefficient of $\theta(2^v z)$ in the basis expansion and $s=v_2(N)-2$, the average therefore equals
~~~math
                 2\sum_{\substack{0\le v\le\min(s,j)\\
                                   v\equiv j\pmod2}} A_v .
                                                         \tag{1}
~~~
For $b_w$ the average is $w_j$, so $w_j=w_{j-2}$ for $j>s$. Conversely, for an eventually two-periodic sequence the finite combination
~~~math
               \tfrac12\sum_{v=0}^m(w_v-w_{v-2})\theta(2^v z)
~~~
has the prescribed positive coefficients by telescoping at each index, and its constant term telescopes to the one asserted. It is modular at every multiple of $4\cdot2^m$. Two modular completions at different levels restrict to a common level. Their constant difference must vanish because a nonzero constant cannot transform with weight $1/2$ under a matrix with nonzero lower-left entry. This proves the classification.

## Best modular approximation of the full normalized minima

For real bounded $w_j$ and $8\mid N$ measure the distance $d_N(w)$ from $b_w$ to the entire holomorphic space $M_{1/2}(\Gamma_1(N))$ by the supremum of the absolute differences of their positive Fourier coefficients, taking the infimum over the approximating form. Put $s=v_2(N)-2\ge1$, and let $\operatorname{osc}(S)=\sup S-\inf S$ for a bounded nonempty set of real numbers. Then
~~~math
  d_N(w)=\tfrac12\max\left\{
      \operatorname{osc}\{w_{s-1+2k}:k\ge0\},
      \operatorname{osc}\{w_{s+2k}:k\ge0\}\right\}.                 \tag{2}
~~~
For any modular approximant its averages in (1) are constant on each indicated tail. The uniform error bounds the error of each average, so each tail's oscillation is at most twice the uniform error, even for complex coefficients. To attain (2), retain all the weights before $s-1$ and replace each indicated tail by the midpoint of its supremum and infimum. The classification supplies a modular completion of those weights at level $N$. Its coefficients vanish outside the odd-square extensions, as do the target coefficients. In particular the odd part of the level cannot improve the bound.

Take the actual normalized scores $a_j=(\ln G_{64\cdot2^j})/(64\cdot2^j)$ and put $h=\inf_P\ln M(P)$. Every candidate of degree $d$ satisfies
~~~math
        2^d M(P)^m\le2^d\|P^{[m]}\|_1\le4^d M(P)^m .
~~~
Jensen's bound gives the lower estimate and multiplication of the one-norms of the linear factors gives the upper estimate. Comparing with each fixed candidate gives $a_j\to h$. A winner at width $m$ gives $G_{2m}\le2^{-d}G_m^2$ by the identity $P^{[m]}(T)P^{[m]}(-T)=\pm P^{[2m]}(T^2)$ and submultiplicativity of the norm, so the $a_j$ decrease strictly. Formula (2) now reads
~~~math
                        d_N(a)=\frac{a_{s-1}-h}{2}.                     \tag{3}
~~~
Thus this unthresholded series admits no exact finite-level weight-$1/2$ completion, and its distance to the modular space tends to zero as the two-part of the level grows. At level eight, any independent proof of a strict improvement on the error $a_0/2$ would give a positive uniform gap. More precisely an approximant with error at most $a_0/2-\epsilon$ gives $\ln M(P)\ge2\epsilon$ for every nontorsion unit. The value of $a_0$ is determined by the single score $G_{64}=278459392$; the strict error improvement is open. [Dyadic score comparison and initial value](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-unrestricted-coefficients-through-the-ninth-dyadic-width)

For dyadic $N=4\cdot2^s$ with $s\ge1$, the width in (3) is $m=64\cdot2^{s-1}=8N$. Hence $16N d_N(a)=\ln G_m-mh$. Under persistence $h=\ln M(P_0)$ and the benchmark degree is ten, giving $16N d_N(a)\le20\ln2$ at every such level. After a first drop all sufficiently late winners have degree at least $56$, yielding $16N d_N(a)\ge56\ln2$ at every sufficiently large dyadic level. A bound $\liminf N d_N(a)<56\ln2/16$ on these levels would therefore establish benchmark optimality. [Persistence and winning-degree lower bound](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

Finiteness of this lower limit is equivalent to attainment of $h$. Indeed every winner of degree $d_m$ at width $m$ satisfies $d_m\ln2\le16N d_N(a)$. A bounded subsequence therefore bounds those degrees, and their measures are bounded by $\exp(a_{s-1})$. Bounded degree and measure give finitely many monic integral polynomials by the coefficient bound. One winner recurs infinitely often and its log measure equals $h$ by convergence of the normalized scores. Conversely, testing an attaining polynomial of degree $d$ gives $16N d_N(a)\le2d\ln2$ for every dyadic $N\ge8$.

## Counting coefficients through two square radii

Write $S(n)=\sum_{1\le l\le n}[q^l]b$ and $Z(n)=S(4n)-2S(n)$. Under persistence $Z(n)\ge0$ at every integer $n$. At every finite first drop, the natural density of integers $n$ with $Z(n)<0$ is exactly $5/16$, independently of $J$. Equivalently the count in $(n,4n]$ falls short of the count through $n$ on this fraction of cutoffs. The two distributions are

| Value of $Z(n)$ | $-2$ | $-1$ | $0$ | $1$ | $2$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Persistence | $0$ | $0$ | $1/4$ | $1/2$ | $1/4$ |
| Finite first drop | $1/16$ | $1/4$ | $3/8$ | $1/4$ | $1/16$ |

Indeed the persistent count at real $x\ge0$ is $A(x)=\lfloor\sqrt x\rfloor+\lfloor\sqrt{x/2}\rfloor$. At a finite drop the count becomes $A(x)-A(x/K)$. The identity $\lfloor2t\rfloor-2\lfloor t\rfloor=\lfloor2\{t\}\rfloor$ reads one binary digit. Put $t=\sqrt n$ and $v=t/\sqrt2$. In the persistent case $Z(n)$ is the sum of the first fractional binary digit of $t$ and of $v$. In the finite case subtract the corresponding digits of $t/2^{\lceil J/2\rceil}$ and $v/2^{\lfloor J/2\rfloor}$, interchanging their order if $J$ is odd. All four digits are distinct coordinate bits since $J\ge3$.

For any fixed positive integer $D$, $(\sqrt n/D,\sqrt{n/2}/D)$ is equidistributed modulo one in the unit square. For each nonzero integer frequency pair its exponential sum has phase $b\sqrt n$ with fixed real $b\ne0$, by irrationality of $\sqrt2$. Comparing the sum through $X$ to the integral costs $O_b(\sqrt X)$ by integration of the absolute derivative. Substitution $u=\sqrt x$ and integration by parts give the same bound for the integral. Weyl's criterion proves the assertion. Taking $D$ a sufficiently large fixed power of two makes the indicated coordinate bits independent fair bits in the limiting distribution. One sum of two fair bits and the difference of two independent such sums give the table.

The first failing comparison also has a deterministic location. It cannot precede $K/4$. When $K\ge256$ some integer square in $[K/4,K/4+3\sqrt K+9]$ fails. Start with $m=\lceil\sqrt K/2\rceil$. At least one of $m,m+1,m+2$, say $l$, has $\{l/\sqrt2\}<1/2$. While the fractional part is at least $1/2$, each step subtracts $1-1/\sqrt2>1/4$. Now $n=l^2$ lies in $[K/4,K/2)$ because $(\sqrt K/2+3)^2<K/2$ for $K\ge256$. Thus $A(4n)-2A(n)=0$, $A(n/K)=0$, and $A(4n/K)=1$. This gives $Z(n)=-1$.

The same density table applies to the bits $\mathbf1_{G_{64\cdot2^j}\ge b^{64\cdot2^j}}$ at the fixed threshold $b=2^{1/128}$. The bits form an initial run of ones by the doubling inequality, and the first three pass since $G_m\ge8$ for every $m$. This last bound uses degree at least two and the nonzero leading and constant coefficients. Thus an independent upper density strictly below $5/16$ for the negative comparisons at this one threshold would prove $M(P)\ge2^{1/128}$ for every nontorsion unit. The table computes the density in each alternative and leaves this strict inequality open.

For the full normalized scores, define $S_a$ and $Z_a$ by the same formulas with $b_a$ in place of $b$. Their limiting law also has an explicit expression. If $U_0,U_1,\ldots$ are independent fair bits, $Z_a(n)$ for uniformly sampled $1\le n\le X$ converges in distribution as $X\to\infty$ to
~~~math
          a_0 U_0+a_1 U_1-\sum_{j\ge0}(a_j-a_{j+2})U_{j+2}.
~~~
Its mean is $h$. Its support has endpoints $2h-a_0-a_1$ and $a_0+a_1$, and the distribution is symmetric about $h$. In particular the mean of $S_a(4n)-2S_a(n)$ converges to $h$ without subtracting any unknown leading term.

To verify the law put $\delta_s=a_{s-1}-a_s$ for $s\ge1$. Summing the telescoping expansion by square classes gives $S_a(x)=a_0 A(x)-\sum_{s\ge1}\delta_s A(x/2^s)$. The two digits contributed by each $s$ are those of $t/2^{\lceil s/2\rceil}$ and $v/2^{\lfloor s/2\rfloor}$. Collecting the repeated bits gives first the weights $a_0,a_1$, then the negative differences in the displayed law. The tail is uniformly bounded by a tail of $2\sum_s\delta_s$, so equidistribution for the finite digit sets passes to the whole law and to its mean. Complementing all bits proves symmetry. Each extremal sign choice on a finite prefix has positive probability, and the tail tends uniformly to zero, proving both endpoints.
