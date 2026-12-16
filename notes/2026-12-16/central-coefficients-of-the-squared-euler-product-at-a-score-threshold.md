# Central coefficients of the squared Euler product at a score threshold

Let $P$ range over minimal polynomials of nontorsion algebraic units, let $P^{[m]}$ have the $m$th powers of its roots with multiplicity, and put $G_m=\min_P2^{\deg P}\|P^{[m]}\|_1$. For a positive threshold $\lambda$, use **all ordinary widths** to form
~~~math
 S_\lambda=\{m\ge1:\ln G_m\ge m\lambda\},\qquad
 F_\lambda(q)=\prod_{m\in S_\lambda}(1-q^m),\qquad
 b_\lambda(n)=[q^n]F_\lambda(q)^2 .
~~~
Write $h=\inf_P\ln M(P)$. If $0<\lambda\le h$, the series $q^{1/12}F_\lambda(q)^2$ equals Dedekind's $\eta^2$ at $q=e^{2\pi i z}$. In particular $b_\lambda(n)=0$ at **every** $n\equiv25\pmod{49}$.

If $h=0$, a coefficient on that very progression satisfies
~~~math
 \ln |b_\lambda(n)|=(2\sqrt2 K+o(1))\sqrt n
 \qquad(\lambda\downarrow0),\qquad K=0.19861\ldots .                 \tag{1}
~~~
There is a prescribed index in (1). Take $D=\sum_{m\in S_\lambda}m$, finite in this case, and take the least $n\ge D$ in the indicated progression. Its coefficient is asymptotic to the signed central coefficient. The conclusion also holds as $\lambda\downarrow h$ for any unattained infimum. The constant $K$ is the classical Sudler constant for finite Euler products. [Sudler's theorem](https://doi.org/10.1093/qmath/15.1.1) · [Definition and size of the constant](https://www.ricam.oeaw.ac.at/files/reports/20/rep20-15.pdf#page=2)

## Which parts the scores retain

For $\lambda>h$ put
~~~math
 T=\min_{H_P<\lambda}\frac{(\deg P)\ln 2}{\lambda-H_P},
 \qquad H_P=\ln M(P),\qquad R=\lfloor T\rfloor .
~~~
For an unattained infimum and $\lambda\downarrow h$ one has $R\to\infty$ and
~~~math
 S_\lambda=\{1,\ldots,R\}\cup B,\qquad
 B\subset(R,2T],\qquad |B|=o(R).                                      \tag{2}
~~~
Indeed the lower and upper score bounds for one polynomial are $2^d e^{mH_P}$ and $4^d e^{mH_P}$. The lower bound retains the full prefix. Testing a polynomial minimizing $T$ removes every $m>2T$. Its degree tends to infinity by bounded-degree finiteness, since $h$ is unattained. On $[(1+\epsilon)T,2T]$, a surviving width needs $\ln\|P^{[m]}\|_1-mH_P\ge\epsilon d\ln2$. The moving-interval estimate for the *individual* polynomial makes the average of this nonnegative excess $o(d)$ on that interval, taking the polynomial time $f(j)=j$. The rest of the possible tail contains at most $\epsilon T+O(1)$ indices. This proves (2) on letting $\epsilon\downarrow0$. In particular $D=(1/2+o(1))R^2$. [Moving-interval estimate and arithmetic hypotheses](where-the-odd-index-score-selector-ends-in-a-moving-window.md#a-uniform-estimate-for-an-individual-polynomial)

## The angular distribution survives the extra parts

The following argument works for any sets (2), regardless of how the extra parts are chosen. Put $e(t)=e^{2\pi i t}$,
~~~math
 f(t)=\log|1-e(t)|,\quad
 J(u)=\frac1u\int_0^u f(t)\,dt,\quad
 K=J(u_*)=\max_{u>0}J(u).
~~~
The maximizer is unique and $1/2<u_*<5/6$. Indeed $\int_0^{1/2}f=\int_0^1 f=0$ by the log-sine integral. The numerator of $J'$ is $u f(u)-\int_0^u f$, whose derivative $u\pi\cot(\pi u)$ changes sign at $1/2$ on $(0,1)$. The numerator is positive at $1/2$ and negative at $5/6$. The positive maximum on $(0,1)$ dominates all later periods since the primitive of $f$ is periodic and the denominator increases. Also $J(-u)=J(u)$.

Let $P_R(q)=\prod_{m\le R,\,m\ge1}(1-q^m)$. For every fixed $\epsilon>0$ there exists $\delta_\epsilon>0$ such that, for sufficiently large $R$,
~~~math
 \sup_{\substack{-1/2\le\theta\le1/2\\
           \bigl|R|\theta|-u_*\bigr|\ge\epsilon}}
 \frac1R\ln|P_R(e(\theta))|\le K-\delta_\epsilon .                    \tag{3}
~~~
To see this, take any sequence $\theta_R$ converging on the circle. At an irrational limit the $R$ points $m\theta_R$ equidistribute by the geometric sum for each fixed nonzero character. This also holds at a rational limit $a/b$ in lowest terms if $R|\theta_R-a/b|\to\infty$, taking representatives near that limit. Truncating $f$ below and then removing the truncation gives upper limit at most its mean zero in both cases.

Otherwise pass to a subsequence with $R(\theta_R-a/b)\to v$ finite. Splitting into residues modulo $b$ gives weak convergence to the average of the laws of $j/b+vU$, with $0\le j<b$ and $U$ uniform on $[0,1]$. If $v=0$ there is an atom at zero and truncation gives upper limit $-\infty$. Otherwise $\prod_{j=0}^{b-1}|1-e(x+j/b)|=|1-e(bx)|$ gives upper limit $J(bv)/b$. For $b\ge2$ it is at most $K/2$. For $b=1$ the excluded neighborhood in (3) separates $|v|$ from the unique maximizer. Compactness, or the same subsequence argument applied to a sequence approaching $K$, proves (3). Without the exclusion the upper limit is at most $K$. At $\theta=u_*/R$ Riemann summation gives the matching value $K+o(1)$, since $f(t)-\ln t$ extends continuously to zero on $[0,u_*]$ and the sums for $\ln(m/R)$ converge after division by $R$. This recovers the exponential rate for the unperturbed product. [The classical saddle point and norms of the sine product](https://jordanbell.info/gs/sineproduct/1-s2.0-S0022247X13003193-main.pdf)

Write $F=P_R\prod_{m\in B}(1-q^m)$. The extra factors increase its circle supremum by at most $2^{|B|}=e^{o(R)}$. To bound the total squared coefficient mass below, recover $P_R$ by dividing $F$ by those factors. Through degree $R(R+1)/2$, the sum of coefficients of their reciprocal product is at most
~~~math
 {\lfloor(R+1)/2\rfloor+|B|\choose |B|}=e^{o(R)} .
~~~
Each part is greater than $R$, so this bound counts all possible multiplicity vectors with at most $\lfloor(R+1)/2\rfloor$ parts. The logarithmic estimate follows from $|B|/R\to0$ and the binomial bound, also for $B$ empty. The largest coefficient of $P_R$ in absolute value is at least its circle supremum divided by its degree plus one. Thus $F$ has a coefficient of magnitude $\exp((K+o(1))R)$. Parseval and the supremum upper bound now give
~~~math
 I=\int_{-1/2}^{1/2}|F(e(\theta))|^2\,d\theta
   =\exp((2K+o(1))R).
~~~
By (3) the probability measure $I^{-1}|F(e(\theta))|^2d\theta$ has exponentially small mass outside every fixed $\epsilon$-neighborhood of $\{-u_*,u_*\}$ in the coordinate $R\theta$. Symmetry gives limiting mass one half at each point.

## A whole interval of signed coefficients

Write $b(n)=[q^n]F(q)^2$. Reciprocity gives $F(q)=(-1)^{|S_\lambda|}q^D F(1/q)$. Consequently $b(D)=(-1)^{|S_\lambda|}I$. The ratio at $D+j$ is the $j$th Fourier coefficient of the probability measure just constructed. For every fixed $C$ it satisfies
~~~math
 \sup_{|j|\le CR}
 \left|\frac{b(D+j)}{b(D)}-\cos(2\pi u_*j/R)\right|\longrightarrow0.  \tag{4}
~~~
Indeed on both neighborhoods the oscillation of the character is at most $2\pi C\epsilon$, and the escaped mass tends to zero. In particular every shift $|j|\le R/4$ has the same sign as the central coefficient and magnitude at least $(\cos(5\pi/12)-o(1))I$. At every bounded shift the ratio tends to one.

For full selection Euler's pentagonal identity implies that $b(n)\ne0$ requires $24n+2=(6a-1)^2+(6b-1)^2$ for some integers $a,b$. A sum of two squares divisible by $7$ is divisible by $49$, since $-1$ is a quadratic nonresidue modulo $7$. For $n\equiv25\pmod{49}$ one has $24n+2\equiv14\pmod{49}$. Thus the modular coefficient vanishes throughout the specified progression. With finite selection the shift to the next such index is at most $48$. Equation (4) proves (1). [Euler's pentagonal identity](https://dlmf.nist.gov/27.14)

One can prescribe a sparse sequence of indices **before** seeing any scores. For each $k\ge1$ let $n_k$ be the least integer at least $k^2/8$ congruent to $25$ modulo $49$. Taking $k$ nearest to $\sqrt{8D}$ gives $|n_k-D|\le(1/4+o(1))R$, so this coefficient also has rate (1) by (4). In particular, for the stated unrestricted scores,
~~~math
 h>0\quad\Longleftrightarrow\quad
 \liminf_{\lambda\downarrow0}\sup_{k\ge1}
 \frac{\ln(1+|b_\lambda(n_k)|)}{\sqrt{n_k}}<2\sqrt2 K .
~~~
For $h>0$ the supremum is zero at all sufficiently small thresholds. If $h=0$, the infimum is unattained by Kronecker's theorem, and the single near-central sample gives the opposite inequality in the lower limit. A strictly subcritical upper bound on these signed partition coefficients from the arithmetic of the unrestricted minima remains open.

For the degree-ten benchmark one can use the same product on the dyadic index $j\ge1$, retaining $j$ whenever the benchmark wins at width $2^{j+5}$. Persistence makes this selector either full or a strict initial segment with $R$ terms. Thus the identical cosine profile applies to any sufficiently late first drop in this encoding, with no exceptional parts $B$. Here $R$ counts successive dyadic widths, while (1) for the positive gap uses ordinary widths. [Dyadic persistence for the benchmark](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## How much squared coefficient mass remains on sums of two squares

Let $\mathcal A=\{n\ge0:12n+1=x^2+y^2\text{ for some }x,y\in\mathbb Z\}$. The full modular series has all its coefficients on $\mathcal A$. Indeed the two integers in the pentagonal representation of $24n+2$ are odd, so half their sum and half their difference represent $12n+1$. For a finite set as in (2) let $W=\sum_n |b(n)|^2$. Then
~~~math
 \frac1W\sum_{n\in\mathcal A}|b(n)|^2\ll\frac1{\sqrt{\log R}} .           \tag{5}
~~~
Even a very weak lower bound on this fraction for the arithmetic scores would suffice. The following proof tracks the distribution across all moduli needed for (5).

Give $n$ probability $|b(n)|^2/W$. For every integer $1\le l\le R/2$, uniformly in the residue $a$,
~~~math
 \Pr(n\equiv a\bmod l)=\frac1l+O(e^{-cR})                                \tag{6}
~~~
for an absolute $c>0$ and sufficiently large $R$ along (2). To see this let $Q=F^2$, so $W=\int|F|^4\ge I^2=\exp((4K+o(1))R)$. The normalized Fourier transform of this distribution at $x$ is the circle integral of $Q(e(\theta+x))\overline{Q(e(\theta))}/W$. For $2/R\le\|x\|\le1/2$ at most one of $\theta$ and $\theta+x$ can belong to the two small arcs from (3), with $\epsilon=1/12$. Their union lies in the circle interval $|\theta|<(5/6+1/12)/R$, whose diameter is less than $2/R$. One factor in the integral therefore saves a fixed exponential by (3), and the other has the global supremum bound. This bounds the transform by $O(e^{-cR})$. Filtering at the $l$th roots of unity proves (6).

For each prime $p\equiv3\pmod4$, $p\ge7$, exclude $n$ when $p$ divides $12n+1$ exactly once. This excludes no member of $\mathcal A$. Its density modulo $p^2$ is $g(p)=(p-1)/p^2$. For a squarefree $d$ made of these primes let $E_d$ mean that every prime divisor of $d$ excludes $n$, and extend $g$ multiplicatively with $g(1)=1$. By the Chinese remainder theorem and (6),
~~~math
        \Pr(E_d)=g(d)+O(d^2 e^{-cR})\qquad (d^2\le R/2).                \tag{7}
~~~
Here is the upper-bound sieve in this setting. Take $z=(R/2)^{1/4}$ and use just the eligible squarefree $d\le z$, including one. Define the multiplicative weight $v(p)=g(p)/(1-g(p))$, $v(1)=1$, and $V=\sum_{d\le z}v(d)$ on this set. Choose real $t_d$ by the finite inversion
~~~math
        \sum_{r\mid d,\ d\le z}t_d g(d)=\frac{\mu(r)v(r)}V
~~~
for each eligible $r$, where $\mu$ is the Möbius function. Inversion gives $t_1=1$ and $|t_d|\le1/g(d)\le d^2$. For $n\in\mathcal A$, $\sum_{d\le z}t_d\mathbf1_{E_d}=1$. Squaring and taking expectation majorizes its probability. All errors in (7) contribute $O(R^{O(1)}e^{-cR})$ since $[d,e]^2\le z^4$. The main term is
~~~math
 \sum_{d,e\le z}t_dt_e g([d,e])
   =\sum_{r\le z}\frac1{v(r)}
       \left(\sum_{r\mid d,\ d\le z}t_dg(d)\right)^2=\frac1V .
~~~
The first equality follows by factoring prime by prime, using $1+1/v(p)=1/g(p)$.

Finally $V\gg\sqrt{\log z}$. Take $w=z^\epsilon$ for a fixed sufficiently small $\epsilon>0$. In the expansion of $\prod_{p\le w}(1+v(p))$ over the eligible primes, normalized to be a probability, the mean of $\log d$ is $\sum_{p\le w}g(p)\log p\ll\log w$ by the elementary Chebyshev bound and partial summation. At least half the weight has $d\le z$ on choosing $\epsilon$ small. Mertens' theorem in the progression $3\bmod4$ gives $\prod_{p\le w}(1+v(p))\asymp\sqrt{\log w}$, since $g(p)=1/p+O(1/p^2)$. This proves (5). [Williams, Mertens' theorem for arithmetic progressions](https://doi.org/10.1016/0022-314X(74)90032-8)

To state a test with finite sums in both cases define
~~~math
 A_\lambda(X)=
 \frac{\sum_{0\le n\le X,\ n\in\mathcal A}|b_\lambda(n)|^2}
      {\sum_{0\le n\le X}|b_\lambda(n)|^2},\qquad X\ge0.
~~~
The denominator contains the constant coefficient one. If $h>0$, then $A_\lambda(X)=1$ for all $X$ once $\lambda$ is sufficiently small. If $h=0$, taking $X=2D$ includes the whole finite polynomial and (5) gives
~~~math
 \inf_{X\ge0} A_\lambda(X)
       \ll \frac{\lambda^{1/6}}{\sqrt{\log(1/\lambda)}}\quad
            (\lambda\downarrow0).                                      \tag{8}
~~~
Indeed a minimizing source for $T$ has $H_P<\lambda$, so the degree-height bound gives $\log d\gg\lambda^{-1/3}\log(1/\lambda)$, and $T\ge d\ln2/\lambda$. Thus a lower bound as small as $c\lambda^{1/6}$, valid for all $X$ along a sequence $\lambda\downarrow0$ with fixed $c>0$, would already prove a positive gap. Establishing any such lower bound from the minimizing polynomials is open. [Degree growth at a vanishing threshold](the-total-variation-of-a-jacobi-period-for-the-first-drop.md)
