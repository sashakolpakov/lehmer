# Reading a positive Graeffe gap from one fixed arc of the diamond spectrum

There is a single sequence of weight-two Eisenstein series at levels $31^j$ for which the limiting proportion of the diamond spectrum in the arc $I=\{e^{i\theta}:|\theta|<\pi/3\}$ is strictly above $1/3$ exactly when the infimum of the logarithmic measures of nontorsion units is positive. The excess gives that infimum within a factor of 31. A finite-level estimate bounds the same discrepancy in terms of the degree and measure of **any individual** competing unit.

For a monic irreducible integer polynomial $P$ of a nontorsion algebraic unit, form $P^{[m]}$ by raising each root to the $m$th power with multiplicity. Let $L$ denote the sum of the absolute coefficients and put

~~~math
   G_m=\min_P 2^{\deg P}L(P^{[m]}),\qquad
   b_m=\frac{\log_2G_m}{m},\qquad h=\inf_P\log_2 M(P).
~~~

The inequalities $M(P)^m\le L(P^{[m]})\le 2^{\deg P}M(P)^m$ give $b_m\ge h$, $b_m\to h$, and, for each individual degree-$d$ input of logarithmic measure $u$ in bits,

~~~math
                         b_m\le u+2d/m.                                      \tag{1}
~~~

Each $G_m$ is an exactly computable positive integer. The golden ratio as a competitor already gives $h<1$. [Finite score calculation and bounds](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-integer-minimum-and-its-binary-relation)

## A single fixed arc

Use the integer itself to prescribe the threshold

~~~math
       \tau(m)=|m^2-1|_{31},\qquad
       e_m=\mathbf1_{31\nmid m}\mathbf1_{b_m\ge\tau(m)},\qquad |0|_{31}=0.
~~~

Thus $e_1=1$. For $m>1$ prime to 31 the score comparison is exactly $G_m^{31^{v_{31}(m^2-1)}}\ge 2^m$. At level $N=31^j$ let $X=(N-1)/2$. Give each unit $a$ the weight $f_j(a)=e_{|m|}$ where $m\in[-X,X]$ represents $a$, and extend by zero on nonunits. Let $A_j$ be the support. This even weight defines the classical Eisenstein series on $\Gamma_1(N)$

~~~math
    -\frac N4\sum_{a=1}^N f_j(a)B_2(a/N)
      +\sum_{m\ge1}m f_j(m)\frac{q^m}{1-q^m}.
~~~

Give each character $\chi$ of $(\mathbb Z/N\mathbb Z)^\times$ the squared Fourier weight $|\widehat f_j(\chi)|^2/\|f_j\|_2^2$, using normalized counting measure. Let $\nu_j$ be the probability measure placing this weight at $\chi(32)$. Orthogonality gives $\int z^k\,d\nu_j=|A_j\cap32^kA_j|/|A_j|$. The following uses powers of the same diamond operator at every level. [Eisenstein series and diamond normalization](the-diamond-operator-at-32-on-eisenstein-series-for-the-first-drop.md#the-scores-and-the-modular-forms) · [Classical Eisenstein expansion](https://www.wstein.org/books/modform/modform/eisenstein.html)

If $h>0$, let $r$ be the least positive integer with $31^{-r}\le h$ and put $D=31^{r-1}$. Then $\nu_j$ converges to the uniform measure on the $D$th roots of unity. If $h=0$, it converges to uniform measure on the full circle. Consequently

~~~math
 \Delta=\lim_{j\to\infty}\bigl(\nu_j(I)-1/3\bigr)
 =\begin{cases}2/(3D),&h>0,\\0,&h=0.\end{cases}                             \tag{2}
~~~

For $\Delta>0$ this gives $3\Delta/62\le h<3\Delta/2$. In particular any fixed positive excess along a subsequence suffices for a positive gap, including when the infimum is unattained.

To prove this for $h>0$, all indices $m\equiv\pm1\pmod{31^r}$ are active because $b_m\ge h$. All remaining units have threshold at least $31^{1-r}>h$, so only finitely many of them are active. At every sufficiently high level, the support therefore differs from the two full residue classes by a bounded number of entries. Multiplication by $32^k$ either preserves their union or moves it off itself. For $k\ne0$ it preserves them exactly when $D\mid k$, by $32\equiv1\pmod{31}$ and $v_{31}(32^k-1)=1+v_{31}(k)$, the latter following by binomial expansion. The limiting moments are $\mathbf1_{D\mid k}$, which characterize the uniform measure on the $D$th roots.

If $h=0$, take any fixed $k\ge1$ and an integer $r>1+v_{31}(k)$. Apart from finitely many indices, every active unit lies in the same pair of residue classes $\pm1\bmod 31^r$, since the other thresholds are at least $31^{1-r}$. Those two classes have disjoint images under $32^k$, so the intersection has bounded size. The supports grow: for every $s\ge1$ the index $m=31^s+1$ has $\tau(m)=31^{-s}$, whereas $b_m\ge2/m>31^{-s}$ follows from the degree penalty. Hence all nonconstant moments tend to zero, proving weak convergence to uniform measure. Both possible limiting measures give zero mass to the two endpoints of $I$. Since $D\equiv1\pmod6$, exactly $2\lfloor D/6\rfloor+1=(D+2)/3$ of the $D$ roots lie in $I$. This proves (2).

## What a finite discrepancy excludes

For any degree-$d$ unit of logarithmic measure $u$ in bits, take an integer $1\le K\le\min(31^{j-2},1/(62u))$. Write $\operatorname{disc}(\nu_j)$ for its supremum absolute discrepancy from uniform measure over circle intervals. At all sufficiently large $N$,

~~~math
 \operatorname{disc}(\nu_j)
   \ll \frac1K+\frac{d(1+\ln K)^2}{|A_j|}
   \ll \frac1K+
       \frac{d(1+\ln K)^2}{N}\left(\frac{\ln N}{\ln\ln N}\right)^3.            \tag{3}
~~~

For $1\le k\le K$ put $s=1+v_{31}(k)$. Then $s+1\le j$ and $u\le 1/(62K)\le 31^{-s}/2$. The class pair $\pm1\bmod 31^{s+1}$ has disjoint image under $32^k$. Every return therefore has at least one endpoint outside that pair. At an active endpoint outside the pair, (1) gives

~~~math
                  31^{-s}\le b_m\le u+2d/m,
                  \qquad m\le4d\,31^s.
~~~

There are at most $8d\,31^s$ such signed endpoints. Counting either end and dividing by $|A_j|$ bounds the $k$th moment by $16d\,31^s/|A_j|$. The Erdős–Turán discrepancy inequality now gives the first estimate in (3), since

~~~math
    \sum_{k\le K}\frac{31^{v_{31}(k)}}k
       =\sum_{0\le a\le\log_{31}K}
          \sum_{\substack{l\le K/31^a\\31\nmid l}}\frac1l
       \ll(1+\ln K)^2 .
~~~

The probability-measure version applies even when several characters give the same eigenvalue. [Erdős–Turán inequality, Theorem 2.4](https://math.hmc.edu/su/wp-content/uploads/sites/10/2019/06/Convergence-of-random-walks.pdf#page=5)

For the second estimate, the degree penalty together with Voutier's bound gives $b_m\gg(\ln\ln m/\ln m)^3$ uniformly at all sufficiently large widths. Thus $b_m\ge B=c(\ln\ln N/\ln N)^3$ for $N/4\le m\le X$ and an absolute $c>0$. Every $m\equiv1\pmod{31^t}$ on this interval belongs to the support when $t$ is the least integer with $31^{-t}\le B$. Its modulus is at most $31/B$, so the interval contains $\gg NB$ such entries. [Uniform bound for the score minima](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes) · [Voutier's theorem](https://arxiv.org/abs/1211.3110)

In particular, if an interval at level $N$ has discrepancy at least $\delta>0$, take $K$ of order $1/\delta$ with a sufficiently large absolute factor and $K\le31^{j-2}$. Every unit with $u\le c_1\delta$ then has degree at least $c_2\delta |A_j|/(1+\ln(1/\delta))^2$, for absolute positive $c_1,c_2$. What remains open in (2) is a strictly positive limiting excess for the actual scores. Equation (3) explains how a finite angular excess constrains all individual competitors at once.

## The exact infimum as the mass at eigenvalue one

A finer assignment of thresholds on the same tower recovers $h$ without the factor 31. Put $Q=31^{j-1}$. For each unit $a$ select the sign giving $a'\in\{a,-a\}$ with $a'\equiv r\pmod{31}$ for $1\le r\le15$. Write $a'=r+31v\pmod N$ with $v\in\mathbb Z/Q\mathbb Z$. For the base-31 digits $v_0,\dots,v_{j-2}$ of its representative in $[0,Q)$ put

~~~math
         t_j(a)=\sum_{i=0}^{j-2}\frac{v_i}{31^{i+1}}.
~~~

Use the even weight $\mathbf1_{b_{|m|}\ge t_j(a)}$ for the centered representative $m$ of $a$. Its comparison is exact since $Qt_j(a)$ is an integer. Denote the resulting diamond measure by $\widetilde\nu_j$. Then

~~~math
                       \lim_{j\to\infty}\widetilde\nu_j(\{1\})=h .          \tag{4}
~~~

Indeed each residue class $s\bmod31$, $1\le s\le30$, contains each threshold $0,1/Q,\ldots,(Q-1)/Q$ exactly once by digit reversal. Write $p_{j,s}$ for its active fraction. At least the thresholds at most $h$ are active. For each $\epsilon>0$, apart from a fixed finite number of signed indices, every active threshold is at most $h+\epsilon$, by $b_m\to h$. Thus $p_{j,s}\to h$ for each class. The subgroup generated by 32 consists of all principal units. The spectral projection for eigenvalue one averages on each of the 30 classes, so its fraction of squared norm is $\sum_s p_{j,s}^2/\sum_s p_{j,s}$. This tends to $h$ when $h>0$. When $h=0$ it is at most $\max_s p_{j,s}\to0$. The denominator is positive because each class has threshold zero. This proves (4) directly at the finite levels.

At $h=0$ these finer measures also tend weakly to uniform measure on the circle. For each fixed $t$, every active threshold below $31^{-t}$ has its first $t$ digits zero. In each class this places all but finitely many active indices in the single residue $a'\equiv r\bmod31^{t+1}$. The exceptions are bounded uniformly in $j$ by the convergence of $b_m$ to zero. For fixed $k\ge1$ choose $t>v_{31}(k)$, so the $32^k$ translate is disjoint in each class. Finally $b_m\gg(\ln\ln N/\ln N)^3$ uniformly for $1\le m\le X$ when $N$ is large, by eventual monotonicity of the lower bound and positivity on the finite prefix. All thresholds up to this bound are active, so the number of active entries tends to infinity. The nonconstant moments again vanish.

## Modularity of the infinite threshold series

Return to the original bits $e_m=\mathbf1_{31\nmid m}\mathbf1_{b_m\ge |m^2-1|_{31}}$. Form the two series

~~~math
          L_*(q)=\sum_{m\ge1}e_m\frac{mq^m}{1-q^m},
          \qquad Z(s)=\sum_{m\ge1}\frac{e_m}{m^s}.
~~~

If $h>0$, set $Q=31^r$ with $r$ as in (2). The active indices consist of the two complete classes $\pm1\bmod Q$ and a finite set of extra indices. The even indicator of those classes gives a classical weight-two Eisenstein series on $\Gamma_1(Q)$ by the character expansion above. Thus $L_*$ is this Eisenstein series plus a rational function of $q$, accounting for its constant and the extra indices. Likewise $Z(s)$ differs by a Dirichlet polynomial from $Q^{-s}(\zeta(s,1/Q)+\zeta(s,1-1/Q))$, so it extends meromorphically with a simple pole of residue $2/Q$ at one. Here $\zeta(s,a)$ is the Hurwitz zeta function. [Hurwitz zeta continuation and residue](https://dlmf.nist.gov/25.11#i)

If $h=0$, let $A(X)=\sum_{m\le X}e_m$ and $B(X)=(\ln\ln X/\ln X)^3$ for large $X$. For each fixed $k$, all but finitely many active indices are $\pm1\bmod31^k$, so $A(X)=o(X)$. On the other hand every sufficiently large interval $(X,2X]$ contains $\gg XB(X)$ active indices. Indeed $b_m\gg B(X)$ on the interval, and all its indices in the class $1\bmod31^t$ qualify if $31^{-t}$ is the largest such power at most the uniform lower bound. It follows that

~~~math
         t^{-2}B(1/t)\ll L_*(e^{-t})=o(t^{-2})\qquad(t\downarrow0).
~~~

For the lower bound keep $1/t<m\le2/t$, where each summand is $\gg1/t$. For the upper bound write $t^2L_*(e^{-t})=t\sum_m e_m K(tm)$ with $K(v)=v/(e^v-1)$ and $K(0)=1$. Up to $R/t$ this is at most $tA(R/t)=o(1)$ for fixed $R$. The tail is at most $\int_{R-t}^\infty K(v)\,dv$ since $K$ decreases. Sending $R$ to infinity proves the upper bound. Hence in this case $L_*$ cannot equal a finite-depth weakly holomorphic quasimodular form of integral weight at fixed congruence level, even after adding a rational function of $q$ or taking a finite sum of weights. Polynomial growth removes all exponential polar terms at the cusp. What remains has a finite cusp principal part in integer powers of $t$, also after adding a rational function of $e^{-t}$. The upper bound removes every term of order $t^{-2}$ or higher. The lower bound exceeds every constant multiple of $t^{-1}$. [Quasimodular cusp expansion](the-fricke-fixed-point-and-quasimodularity-of-the-first-drop-lambert-series.md#the-cusp-expansion-excludes-every-finite-depth-after-a-drop)

The same zero-gap case gives abscissa of convergence one for $Z$, by the lower count on each dyadic interval. Partial summation using $A(X)=o(X)$ gives $(\sigma-1)Z(\sigma)\to0$ as $\sigma\downarrow1$. Yet $Z$ has a singularity there which admits no meromorphic continuation. Indeed, for $0<\eta<1/4$ the contribution to $Z''(1+\eta)$ from $2^k<m\le2^{k+1}$ is $\gg(\ln k)^3/k$ for sufficiently large $k\le1/\eta$. Summing shows $Z''(1+\eta)\gg(\ln(1/\eta))^4$. This excludes a holomorphic continuation through one, and the vanishing limit of $(\sigma-1)Z(\sigma)$ excludes a pole. Thus meromorphic continuation of the actual $Z$ to a neighborhood of this single point is equivalent to a positive gap. Establishing this continuation remains open.

## A recurrence for counts at geometric widths would suffice

Fix any integer base $B\ge2$ and let $a_k=\sum_{1\le m<B^k}e_m$. A positive gap holds exactly when this single sequence satisfies an eventual linear recurrence with constant complex coefficients. When $h>0$, the support agrees with two classes modulo a fixed $Q=31^r$ up to finitely many exceptions. Counting those classes gives $a_k=2B^k/Q$ plus an eventually periodic correction, since $B^k\bmod Q$ is eventually periodic.

When $h=0$, the density is zero but the lower bound for the support above gives $a_k/B^k\to0$ and $a_k^{1/k}\to B$. These two limits exclude a constant-coefficient recurrence. Indeed its solutions on a tail are sums of polynomials in $k$ times distinct exponentials $\lambda^k$. If $R$ is the largest modulus and $j$ the largest polynomial degree at that modulus, dividing by $R^k k^j$ leaves a nonzero sum of distinct unit-modulus exponentials plus $o(1)$. The Cesàro mean square of the sum tends to the sum of the squared coefficient moduli. In particular the upper exponential rate is $R$, so $R=B$, whereas $a_k=o(B^k)$ would make that same mean square zero.

Consequently, a finite automaton reading $m$ in any fixed integer base and recognizing $e_m=1$ would prove a positive gap. Such an automaton can be made to ignore leading zeroes. If $T$ sums its digit-transition matrices, counting all words of length $k$ gives $a_k$ as a fixed matrix entry pairing for $T^k$, taking $e_0=0$. Cayley–Hamilton gives the recurrence. Conversely an eventually periodic support is recognized in every base. By Christol's theorem it would even suffice to exhibit a single nonzero polynomial equation over $\mathbb F_2(q)$ for the ordinary series $\sum_{m\ge1}e_m q^m$ reduced modulo two. No such equation for the actual threshold bits has been obtained. [Christol's theorem, Bostan, Christol and Dumas](https://arxiv.org/abs/1602.00545)
