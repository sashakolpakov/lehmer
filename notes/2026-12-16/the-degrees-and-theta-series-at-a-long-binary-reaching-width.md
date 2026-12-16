# The degrees and theta series at a long binary reaching width

Put $Q=\ln p$ and $D=(\ln Q/\ln\ln Q)^3$ for a sufficiently large prime $p$. For $x\in\mathbb F_p^\times$ let $Y_m(x)$ count the distinct subset sums of $1,x,\ldots,x^{m-1}$, and let $w_\delta(x)$ be the least $m$ with $Y_m(x)\ge p^\delta$. Fix $0<\delta<1$.

There is a constant $A_\delta$ with the following property at every sufficiently large prime. If $\varphi(\operatorname{ord}_p x)>Q$ and $w_\delta(x)>A_\delta QD$, then $x$ is a root modulo $p$ of an irreducible monic reciprocal unit polynomial with degree $d$ and logarithmic Mahler measure $H$ satisfying

~~~math
  c_\delta\frac{Q}{\ln Q}<d\le C_\delta\frac{Q}{\ln D},
  \qquad
  \frac{c}{D}\le H\le C_\delta\frac{(\ln D)^{\delta/2}}{D}.       \tag{1}
~~~

Consequently the number of such multipliers, even on including every order, is at most

~~~math
 Q^{O(1)}\exp\!\left(C_\delta
       \frac{Q}{D(\ln D)^{1-\delta/2}}\right).                     \tag{2}
~~~

The upper degree cutoff saves a factor $\ln D$ in the exponent of the previous exceptional count. The lower cutoff identifies degrees at which direct norm transfer already gives the desired ordinary width. For the remaining degrees a separate sufficient condition below concerns the theta series of the stable quotients of a single relation lattice. The sharp reverse Minkowski conjecture for stable lattices would imply $w_\delta(x)=O_\delta(QD)$ uniformly for all $\varphi(\operatorname{ord}_p x)>Q$. The conclusion also holds unconditionally under a bounded-rank condition on the last quotients. [Previous block and exceptional-multiplier bounds](how-many-disjoint-binary-blocks-match-a-larger-digit-alphabet.md)

## A smaller degree cutoff from repeated power bases

We first use any $K=K(p)\to\infty$ and suppose $Y_{\lfloor KQ\rfloor}(x)<p^\delta$. Take

~~~math
 T=\left\lfloor c_\delta KQ/(\ln K)^{\delta/2}\right\rfloor,
 \qquad b=\lfloor Q\rfloor,
~~~

where $c_\delta>0$ will be sufficiently small. Write $L_j\subset\mathbb Z^j$ for the kernel of evaluation at $x$, with the Euclidean metric on coefficient vectors. Truncate its stable filtration after its last log-slope at most one, and let $q_j$ be the codimension of the resulting subspace $V_j$. The lattice is integral of determinant $p$. Its slopes are nonnegative and sum, with their ranks, to $Q$, so $q_j\le b$.

If $q_j=0$ for some $T\le j\le T+b+1$, every sublattice of $eL_j^*$ has determinant at least one. The covering and rounding argument then gives, for the binary box $A=S_j(x)$, an integer $B\asymp_\delta\sqrt{\ln K}$ such that $\ln |BA|\ge(1-1/K)Q$. In detail, use an $\ell^s$ covering with $s=C_\delta\ln K$, and representatives with $\sum|z_i|^s\le j(Ce\sqrt s)^s$. Round modulo an odd integer of size $B+1\asymp\sqrt{s}$. The quotient vectors have one-norm at most $j4^{-s}$ when the constant in $B$ is sufficiently large. Their log count is at most $Cj4^{-s}\ln(2\cdot4^s)\le Q/K$. The centered remainders are a translate of the digit box with digits $0,\ldots,B$. [Covering and quotient count](a-uniform-width-for-realizing-every-slope-with-palindromic-binary-sums.md#bounding-the-cost-of-the-large-digits)

Apply the disjoint-block comparison to the dilates $A,x^jA,x^{2j}A,\ldots$. At most $O_\delta(B^{\delta/(1-1/K)})=O_\delta((\ln K)^{\delta/2})$ ordinary contiguous blocks yield more than $p^\delta$ values. For large $K$ we have $j\le2T$, so the total width is at most $\lfloor KQ\rfloor$ by our choice of $c_\delta$. This contradicts the hypothesis. [Disjoint-block comparison, equation (3)](how-many-disjoint-binary-blocks-match-a-larger-digit-alphabet.md#comparing-arbitrary-dilates-of-a-binary-box)

Thus all $q_j$ in the interval are positive. They are nonincreasing there, since both zero padding and the one-position polynomial shift embed $V_j$ into $V_{j+1}$. Some adjacent pair has the same codimension $q$. At its first width $j$ the low subspace consists of a primitive polynomial $P_0$ times all polynomials of degree below $j-q$, with $\deg P_0\le q$. Its integer points vanish at $x$, since any surviving evaluation would give its modular sublattice determinant at least $p$ while the complementary quotient has determinant greater than one. The low lattice has determinant at least $M(P_0)^{j-q}$ by the Gram determinant of its polynomial shifts. Choose an irreducible factor $P$ marked at $x$. The degree $d\le q\le Q$ excludes a cyclotomic factor when $\varphi(\operatorname{ord}_p x)>Q$. Moreover

~~~math
        H=\ln M(P)\le Q/(j-q)\ll_\delta (\ln K)^{\delta/2}/K.      \tag{3}
~~~

This tends to zero. The leading and constant coefficients have absolute value one because $M(P)<2$ and $x\ne0$. Choose the leading sign positive. Smyth's lower bound for nonreciprocal nontorsion units gives reciprocity for large $K$. [Filtration at two consecutive widths and its Gram bound](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Write $h_j(\alpha)$ for the Shannon entropy of the fair binary sum at a complex root $\alpha$ of $P$. At this same prefix,

~~~math
             h_j(\alpha)\le \ln Y_j(x)+Cq\ll Q.                      \tag{4}
~~~

Indeed the projection of the original word off $V_j$ determines its value at $\alpha$. Given the modular endpoint, this projection lies in a translate of the high quotient lattice $\Gamma$. For the fair bits the conditional entropy of that projection is bounded by $\ln\sum_{v\in\Gamma}e^{-\|v\|^2/2}$, using the Hellinger overlap with each translate. Every rank-$i$ sublattice of $\Gamma$ has determinant greater than $e^i$, so the Gaussian mass bound makes this logarithm $O(q)$. [Conditional entropy transfer, equation (4)](../../research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#from-an-unusually-small-increment-to-a-native-word)

For the reverse bound group the first $kd$ powers into $k=\lfloor j/d\rfloor$ consecutive integral power bases. Each basis individually maps Haar measure on the character torus of $\mathbb Z[\alpha]$ to uniform measure on the $d$-torus. Fourier inversion, absolute values and Hölder across the $k$ bases bound every endpoint probability by

~~~math
  \left(\int_0^1|\cos(\pi u)|^k\,du\right)^d\le(C/\sqrt{k})^d .
~~~

The remaining independent bits preserve that upper bound. Since $d\le Q$, we have $k\gg_\delta K/(\ln K)^{\delta/2}$. Equation (4) now implies $d\ll_\delta Q/\ln K$.

The degree and measure cutoffs show that at every prime the number of marks with $Y_{\lfloor KQ\rfloor}<p^\delta$ is at most

~~~math
 Q^{O(1)}\exp\!\left(C_\delta\frac{Q}{K(\ln K)^{1-\delta/2}}\right)
                                                               \tag{5}
~~~

as $K\to\infty$. Indeed the Dubickas–Konyagin count at an occupied degree $d$ and logarithmic cap $H_0=C_\delta(\ln K)^{\delta/2}/K$ gives $\exp(O(dH_0))$ candidates in this range by their lower degree cutoff and Louboutin's measure bound. Each polynomial contributes at most $d$ roots. Orders $r$ with $\varphi(r)\le Q$ add $O(Q^4)$ marks since $r\le2\varphi(r)^2$. [Polynomial count and its lower cutoff](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3) · [Application at attained degrees](how-many-disjoint-binary-blocks-match-a-larger-digit-alphabet.md#the-number-of-exceptional-multipliers)

## Degrees where all-prime norm transfer suffices

At every nontorsion marked unit of degree $d\le Q$, Dobrowolski's bound gives $H\ge c/D$ uniformly, using finiteness at bounded degree. Take $K=A_\delta D$ with $A_\delta$ a sufficiently large constant. For the unit just obtained, set $\delta'=(1+\delta)/2$ and $u=\lceil\delta'Q/H\rceil$. Then $u\le\lfloor KQ\rfloor$, $H=o(1)$, and the ordinary native support has log size at least $u(1-e^{-2H})/2>\delta Q$. If $d\le (1-\delta)Q/(4\ln Q)$, we have

~~~math
            d\ln u+(u-1)H<Q
~~~

for large $p$, since $\ln u\le(1+o(1))\ln Q$. A signed difference of width $u$ with nonzero native value has absolute norm at most $u^d e^{(u-1)H}<p$. Thus every native distinction persists at $x$, contradicting the hypothesized width. This proves (1), and (5) gives (2). [All-width native support and norm transfer](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

## A fixed Gaussian scale on the stable quotients

For every high-order mark as above there is a prefix $t\ll QD$ whose relation lattice $L=L_t$ has all its log-slopes in $[0,1]$. Indeed, if the high codimension stayed positive through $m=\lceil C QD\rceil$, the last adjacent equal positive pair after $\lfloor Q\rfloor$ would occur at $j\ge m-Q$. The same determinant argument as in (3) would give a nontorsion unit of degree at most $Q$ and log measure at most $Q/(m-2Q)$, contrary to Dobrowolski for sufficiently large absolute $C$. Write the stable filtration of this prefix as $0=L_0\subset\cdots\subset L_a=L$. Its orthogonal quotient lattices are $r_i U_i$, where $U_i$ is determinant-one stable of rank $d_i$. Then $1\le r_i\le e$ and $\sum_i d_i\ln r_i=Q$. [Prefix argument and stable filtrations](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Write $\rho_s(U)=\sum_{v\in U}e^{-\pi\|v\|^2/s^2}$ and $\theta(s)=\rho_s(\mathbb Z)$. For any positive integer $l$, the collision probability of the fair ordinary word at width $lt$ is at most

~~~math
  \frac{\rho_s(L)}{\theta(s)^t},\qquad s=\sqrt{l}.                \tag{6}
~~~

The collision formula averages the product of the squared Fourier moduli over the characters of $\mathbb F_p$. Split it into $l$ contiguous blocks of width $t$. Each block permutes the frequencies of the first one; Hölder majorizes the average by that for one block with each factor raised to power $l$. At phase $u$ the resulting $\cos^{2l}(\pi u)$ is at most $e^{-l\pi^2\|u\|_{\mathbb R/\mathbb Z}^2}$. Since $s^2=l\le\pi l$, this exponential is at most the characteristic function of integer digits of law $e^{-\pi j^2/s^2}/\theta(s)$. The Poisson formula gives the latter inequality by pairing opposite terms after centering $u$; each pair contributes a factor $\cosh(2\pi s^2 j u)\ge1$. Averaging the product of these nonnegative characteristic functions gives exactly the right side of (6). [Discrete Gaussian comparison at binary power sites](../../research/lehmer-mahler-measure/how-prediction-lengths-add-fair-binary-entropy-on-the-original-power-sites.md#original-bits-binomial-ratios-and-prediction-lengths)

Suppose each normalized quotient $U_i$ satisfies the sharp Gaussian mass comparison at the single scale $s/r_i$, meaning $\rho_{s/r_i}(U_i)\le\theta(s/r_i)^{d_i}$. A translated lattice has Gaussian mass at most its centered mass, so summation along the filtration bounds (6) by

~~~math
              \prod_i\left(\frac{\theta(s/r_i)}{\theta(s)}\right)^{d_i}.
                                                                    \tag{7}
~~~

The one-dimensional Poisson identity $\theta(v)=v\theta(1/v)$ gives $d\ln\theta(v)/d\ln v\to1$ as $v\to\infty$. For any $\delta<\delta'<1$, fix $l=l_\delta$ sufficiently large that this logarithmic derivative is at least $\delta'$ at every $v\ge s/e$. Integrating gives $\theta(s/r_i)/\theta(s)\le r_i^{-\delta'}$. Thus (7) is at most $p^{-\delta'}$. Cauchy–Schwarz gives $Y_{lt}\ge p^{\delta'}$. This proves the claimed conditional bound, with collision entropy as well as support. The sharp comparison for stable lattices at arbitrary scale is an open problem. [Regev and Stephens-Davidowitz, Theorem 1.6 and the sharp question](https://arxiv.org/pdf/1611.05979#page=5)

There is an unconditional instance of this argument. Fix $\eta>\delta$ with $\eta\le1$ and a rank bound $R$. Suppose some final segment of the stable quotients has $d_i\le R$ and carries $\sum d_i\ln r_i\ge\eta Q$. The earlier filtration lattice of rank $b'$ is a sublattice of $\mathbb Z^t$, so its Gaussian mass is at most $\theta(s)^{b'}$ at every scale. Indeed a projection onto $b'$ suitably chosen integer coordinates is injective on this lattice and contracts Euclidean lengths. For the final segment the large-scale case of Regev and Stephens-Davidowitz, Theorem 1.6, applies when $s/e\ge\sqrt{(R+2)/(2\pi)}$. Enlarge $l$ until also the logarithmic derivative above exceeds $\delta/\eta$. Then (6) is at most $p^{-\delta}$, and $w_\delta(x)\ll_{\delta,\eta,R}QD$ without any conjectural theta estimate. Whether all the required marks have a uniform width $O_\delta(QD)$ remains open.

## A modular function evaluated at one fixed CM point

For a lattice $A\subset\mathbb Z^t$ put $\Theta_A(z)=\sum_{v\in A}e^{2\pi iz\|v\|^2}$, and use the prefix $L=L_t$ above. The function

~~~math
    F_{p,x,t}(z)=\frac{\Theta_L(z)^2}{\Theta_{\mathbb Z}(z)^{2t}}
~~~

is a scalar modular function on $\Gamma_0(4p^2)$ with rational Fourier coefficients at infinity. To see this, take the integral quadratic form on two copies of $L$ with value the sum of the squared lengths. If $B$ is an integral basis matrix of $L$ in $\mathbb Z^t$, its even Gram matrix has two blocks $2B^{\mathsf T}B$. Since $|\det B|=p$, multiplying the inverse Gram matrix by $4p^2$ gives an integral matrix with even diagonal. Its determinant before inversion is $2^{2t}p^4$. The squared numerator and the denominator are thus forms of weight $t$, with the same quadratic character at level $4p^2$. Their Fourier series have integer coefficients and denominator constant term one. The denominator is nonzero in the upper half-plane by the Jacobi triple product. The constant terms of the modular function at the cusps $\infty$ and $0$ are $1$ and $p^{-2}$ respectively, the latter by Poisson summation and $\det L=p$. [Theta transformation law for integral quadratic forms](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_40)

With $s=\sqrt{l}$ the right side of (6) is exactly $\sqrt{F_{p,x,t}(i/(2l))}$. Thus a bound $F_{p,x,t}(i/(2l))\le p^{-2\delta}$ at a single fixed imaginary quadratic argument suffices. The argument is independent of $p$, $t$ and $x$ once $l$ has been chosen. The rational Fourier expansion at the rational cusp defines the function over $\mathbb Q$. The CM elliptic curve has algebraic $j$-invariant, and its cyclic subgroup of order $4p^2$ is defined over $\overline{\mathbb Q}$. Thus the value of the regular function at this point is algebraic. If $Y_{lt}<p^\delta$, Cauchy–Schwarz and (6) give the strictly opposite inequality. With $l$ chosen for the derivative bound at $\delta'>\delta$, the same failure forces

~~~math
 \prod_i
  \frac{\rho_{s/r_i}(U_i)}{\theta(s/r_i)^{d_i}}
     >p^{\delta'-\delta}.
~~~

Indeed the Gaussian mass of $L$ is bounded above by the product of the block masses, while the comparison product (7) is at most $p^{-\delta'}$. This quantifies the violation of the sharp stable-lattice inequality which would be needed. Modularity gives the CM evaluation and the cusp constants. Uniform control of that evaluation in growing level and weight is a further estimate. [Milne, modular equations and algebraicity of CM invariants, §§6 and 12](https://www.jmilne.org/math/CourseNotes/MF.pdf#page=124)

## The first moment and the first threshold of the CM values

Keep the positive integer $l$ fixed and put $s=\sqrt l$. For every multiplier $x\ne0$ and every width $m\ge1$ use its integral relation lattice in the same modular-function formula and set

~~~math
 G_m(x)=\sqrt{F_{p,x,m}(i/(2l))},\qquad
 a=\frac{\theta(s/p)}{\theta(s)},\qquad b=-\ln a .
~~~

For every subset $E\subset\mathbb F_p^\times$ one has the finite estimate

~~~math
 |E|a^m\ \le\ \sum_{x\in E}G_m(x)
       \ \le\ |E|a^m+(m-1)(1-a^m).                               \tag{8}
~~~

Indeed choose independent integer digits $Z_j$ with probabilities $e^{-\pi k^2/s^2}/\theta(s)$ and reduce $f(T)=\sum_{j<m}Z_jT^j$ modulo $p$. The definition of the lattice sum gives $G_m(x)=\Pr(f(x)=0)$. Each coefficient vanishes modulo $p$ with probability $a$. The zero polynomial contributes $|E|$ roots with probability $a^m$, and every other polynomial has at most $m-1$ roots. This proves both bounds. If desired, the last term in (8) can be reduced to $\sum_{j=1}^{m-1}(1-a^j)(1-a^{m-j})$. A nonzero polynomial has at most as many nonzero roots as the difference between its last and first occupied exponents. Its expected difference, counted as zero for the zero polynomial, is the sum of the probabilities that each cut has an occupied site on both sides.

These bounds also apply with a multiplier-dependent width $t_x\ge m$ in the **upper** estimate. In fact $G_m(x)$ decreases with $m$: Fourier inversion averages the product of the $m$ digit characteristic functions, each of which takes values in $(0,1]$ by Poisson summation. The trivial character gives $G_m(x)\ge1/p$. For fixed $p$, the other characters decay to zero with $m$, as all sites are nonzero and each nontrivial one-digit Fourier value is strictly below one.

In the selected lattice prefixes above, $t_x\ge\lceil Q\rceil$: their $t_x$ log-slopes, counted with multiplicity, are at most one and sum to $Q$. Choose $l\ge8$, so $b\to\ln\theta(s)>1$ since $\theta(s)\ge s$. For large $p$ we may take $m=\lceil Q/b\rceil\le\lceil Q\rceil$. Then for any subset $E$ supplied with these prefixes,

~~~math
       \frac{|E|}{p}\le\sum_{x\in E}G_{t_x}(x)
              \le \frac{Q}{\ln\theta(\sqrt l)}+O_l(1).              \tag{9}
~~~

Here $pa^m\le1$ and $b=\ln\theta(s)+O_s(e^{-\pi p^2/s^2})$. In particular at each prime at most $O_l(p^\delta\ln p)$ of the marked CM values exceed $p^{-\delta}$ after taking their positive square roots.

There is an all-prime first-threshold statement at fixed $l\ge1$ which uses the zero-polynomial contribution in (8) on both sides. Let $v_\delta(x)$ be the first $m$ with $G_m(x)\le p^{-\delta}$ and put $m_*=\lceil\delta Q/b\rceil$. Then $v_\delta(x)\ge m_*$ at every $x$, and

~~~math
   v_\delta(x)\in\{m_*,m_*+1\}
   \quad\text{outside at most}\quad
          \frac{m_*p^\delta}{1-a}\quad\text{multipliers}.            \tag{10}
~~~

The lower bound follows from $G_m(x)\ge a^m$. Apply (8) at $m=m_*+1$ to the exceptional set where $G_m(x)>p^{-\delta}$. Subtraction of $|E|a^m$, using $a^m\le a p^{-\delta}$, gives (10). Hence at every prime a proportion $1-O_{l,\delta}(p^{\delta-1}\ln p)$ of all multipliers attain the CM threshold to within one step of its universal lower bound. For these same multipliers (6) gives $Y_{l(m_*+1)}(x)\ge p^\delta$. The one-step localization is for the CM values. The comparison gives the corresponding ordinary binary reaching width an upper bound.
