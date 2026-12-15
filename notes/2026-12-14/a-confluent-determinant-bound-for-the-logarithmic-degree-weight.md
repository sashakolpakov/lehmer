# A confluent determinant bound for the logarithmic degree weight

For the original admissible reciprocal polynomial $P$ of degree $d\ge8$, write $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$. Let $A=6699930380939695/3764070142747764$ and $B=29968795561458211947615/20148679502331732000352$ be the respective ratios of the octic $P_8=X^8-X^5-X^4-X^3+1$ and the degree-ten Lehmer polynomial $P_{10}$. Then for every real $s\ge3$,

~~~math
      \min_P (\ln d)^s\ln R(P)
           =\min\{(\ln8)^s\ln A,\;(\ln10)^s\ln B\}.
~~~

At $s=3$ the degree-ten trial wins. With $n=\lceil\log_2d\rceil$ one instead has $\min_P n^3\ln R(P)=27\ln A$, attained in degree eight. For powers of the degree itself, the two-polynomial minimum previously evaluated for exponents at least $5/4$ holds throughout $\eta\ge1$. In particular $\min_P d\ln R(P)=10\ln B$. [Admissibility and both exact Gram ratios](the-first-switch-in-the-degree-weighted-gram-determinant.md)

A slower weight also has its exact minimum. For every real $\tau\ge64$ let

~~~math
                 w_\tau(d)=\left(\frac{\ln d}{\tau+\ln\ln d}\right)^3 .
~~~

Then $\min_P w_\tau(d)\ln R(P)=w_\tau(10)\ln B$. For each fixed shift the weight is asymptotic to $(\ln d/\ln\ln d)^3$. Here the classical effective bound gives a positive asymptotic lower constant after weighting. It suffices for the cutoff because that constant exceeds the value of the trial polynomial. The unrestricted margin $\inf_P\ln R(P)$ is open. [Finite degree criterion at the unweighted endpoint](a-finite-degree-cutoff-at-every-sublinear-power-of-the-coefficient-index.md#the-endpoint-and-the-original-gram-ratios)

## The determinant with multiplicities on prime powers of the slope

Let $\alpha$ be a nontorsion algebraic unit with $d$ distinct conjugates $\alpha_i$, no two of which have a root-of-unity quotient. Put $H=\ln M(\alpha)$ and $K=\mathbb Q(\alpha)$. Take a finite list $S$ consisting of one and distinct primes. Give each $j\in S$ a positive integer multiplicity $m_j$. Define

~~~math
   T=\sum_j m_j,\qquad U=\sum_j j m_j,\qquad V=\sum_j m_j^2,\qquad N=dT,
   \qquad C(m)=\sum_{i=0}^{m-1}\ln\left((2i+1)(i!\binom{2i}{i})^2\right).
~~~

If $\delta\le d^{-1}\ln|\mathrm{disc}(K)|$, then

~~~math
    H\ge\frac{2m_1\sum_{p\in S\setminus\{1\}}m_p\ln p
              +V(\delta-\ln N)+\sum_j C(m_j)}{2TU}.                 \tag{1}
~~~

The improvement used here keeps the Euclidean volume of the derivative columns at one node together in Hadamard's determinant inequality. The use of resultants and the field discriminant on the other side is the Cantor–Straus argument in Voutier. [Voutier, Lemmas 4–8](https://arxiv.org/pdf/1211.3110#page=7)

Use as nodes $\beta=\alpha_i^j$ with multiplicity $m_j$. All are distinct. At equal powers this follows from the quotient hypothesis. For different powers $j,k$, conjugacy would give $jh(\alpha)=kh(\alpha)$ by invariance and the power law for absolute height, impossible since $h(\alpha)>0$. Thus $\mathbb Q(\alpha^j)=K$. The $N$ by $N$ confluent Vandermonde matrix has columns indexed by a node and by $0\le i<m_j$. Its row $0\le l<N$ has entry $\binom li\beta^{l-i}$, taken as zero for $l<i$. Its determinant is, up to sign, the product of node differences with exponent the product of the two multiplicities.

The squared determinant therefore contains the discriminant of each power polynomial to the exponent $m_j^2$. Every such discriminant is divisible by $\mathrm{disc}(K)$. Each cross-resultant is a nonzero integer. For the pair $1,p$, the power polynomial and the original polynomial agree modulo $p$ by Frobenius. Evaluating the power polynomial at $\alpha$ gives an element of $p\mathbb Z[\alpha]$, so its norm is a multiple of $p^d$. Taking logarithms gives the lower bound $dV\delta+2d m_1\sum_{p}m_p\ln p$.

For the upper bound, first project the groups of columns successively onto the complement of the earlier columns. Projection cannot increase the volume of a group. The product of the squared group volumes before projection therefore bounds the squared determinant above. At one node $\beta$ of multiplicity $m$, Cauchy–Binet expresses the squared volume as a sum of squared minors. In rows $l_1<\cdots<l_m$ the power of $|\beta|$ multiplying the corresponding squared minor at $\beta=1$ is $2\sum_{i=1}^m(l_i-i+1)$, between zero and $2m(N-m)$. The squared volume is at most $\max(1,|\beta|)^{2mN}$ times its value at one.

We give the latter value explicitly. On the grid $0\le l<N$ with counting measure, orthogonalize the columns $l\mapsto\binom li$. The squared norm of column $i$ after removing the previous columns is

~~~math
          \frac{(i!)^2}{(2i)!}\binom{N+i}{2i+1}
             \le\frac{N^{2i+1}}{(2i+1)(i!\binom{2i}{i})^2}.
~~~

For a direct proof set $f(l)=l^{\underline i}(l-N)^{\underline i}$ with falling factorials, and take the $`i`$th forward difference divided by $(2i)!$. This polynomial has the same leading term as $\binom li$. Summation by parts $i$ times kills all lower degrees because $f$ vanishes on $0,\ldots,i-1$ and $N,\ldots,N+i-1$. Its inner product with $\binom li$ is $(i!)^2/(2i)!$ times $\sum_l\binom li\binom{N+i-1-l}{i}=\binom{N+i}{2i+1}$. This is its squared norm. The upper bound follows from $(N+i)!/(N-1-i)!=N\prod_{j=1}^i(N^2-j^2)\le N^{2i+1}$.

Multiplying within each group, then across all groups, gives the upper log bound $2NUH+dV\ln N-d\sum_j C(m_j)$. Comparing with the lower bound proves (1).

## The bounds in degrees at least 56

For $56\le d\le64$ use powers and multiplicities in the following order.

~~~math
 (1,5,7,11,13,17,19,23,29,31),\qquad (12,1,1,2,2,2,2,1,1,1).
~~~

Use $\delta=\ln(14.39)$ throughout this range. Poitou's unconditional numerical lower bound for the root discriminant at degree 56 exceeds $14.3993$. It applies in every signature: the coefficient of $r_1$ in the lower bound from the explicit formula is nonnegative for the chosen nonnegative kernel. With this kernel fixed, increasing $d$ decreases the subtracted term proportional to $1/d$. Alternatively the table lists bounds at degrees 56, 58, 60 and 64, and degree 62 can use the degree-60 kernel. The resulting estimate (1) exceeds $0.03839$ at 56 and $0.03645$ at 64. [Poitou, explicit formula and bounds, pp. 6-10–6-17](https://www.numdam.org/article/SDPP_1976-1977__18_1_A6_0.pdf#page=11)

At even $66\le d\le8192$, use $\delta=3.108-8.6d^{-2/3}$ and maximize two evaluations of (1). The first uses the preceding profile. The second gives multiplicity $k$ to one and multiplicity one to the first $r$ primes. In order of $n=7,8,\ldots,13$ the respective $(k,r)$ are $(9,13),(9,15),(9,16),(9,18),(9,19),(10,22),(10,24)$. Write $h_d$ for the resulting lower bound, also using the specified profile in degrees 56 through 64. The Arb certificate checks all the following strict inequalities on this finite range:

~~~math
   2d h_d>10\ln B,\quad 2n^3 h_d>27\ln A,\quad
   2(\ln d)^3h_d>(\ln10)^3\ln B,\quad 2w_{64}(d)h_d>w_{64}(10)\ln B .
~~~

For use with binary sumsets the same certificate verifies, for $I(h)=(1-e^{-2h})/2$,

~~~math
       (\ln d)^3 I(h_d)>1.983,\qquad
       w_{64}(d)I(h_d)>\frac{1.983}{(64+\ln\ln10)^3}.
~~~

The stable units used here are exactly those required by the arithmetic argument for (1). [Arb certificate](verify_confluent_logarithmic_degree_cutoff.py) · [Voutier, Lemma 4](https://arxiv.org/pdf/1211.3110#page=7)

At $d\ge8192$ use $h_d=(\ln\ln d/\ln d)^3/4$. For the three logarithmic Gram comparisons just use $n\ge\ln d/\ln2$ and the monotonicity of both $\ln\ln d$ and $\ln\ln d/(64+\ln\ln d)$. At the endpoint 8192 their lower bounds already exceed the indicated trials. For the linear degree weight the growing bound $4d/(\ln(3d))^3$ suffices. The binary comparisons follow in the same way from $I(h_d)\ge h_d/(1+2h_d)$, with $h_d<0.02$ decreasing on this tail. [Voutier, Theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=3)

## The exact lower-degree comparisons

The bound $\ln R(P)\ge2H$ gives all the large-degree exclusions. In degrees eight and ten the least ratios are $A$ and $B$ by the published census and the exact determinant comparisons. In degree 12 use $M>1.22$. In even degrees 14 through 54 use $M>7/6$. The weights are increasing in these ranges. Substituting the endpoints strictly excludes every one of these degrees for each of the four Gram comparisons.

At $\eta\ge1$ the ratios $(d/10)^\eta$ increase with $\eta$ for $d>10$. Similarly for the ratio $(\ln d/\ln10)^s$ when $s\ge3$. For $d>10$, the ratio $w_\tau(d)/w_\tau(10)$ increases with $\tau$, so the comparisons at 64 suffice. For degree eight that ratio decreases to $(\ln8/\ln10)^3$ as $\tau$ increases, and even this limiting comparison puts $P_8$ above $P_{10}$. The octic is the unique dyadic-log winner up to reflection, since in degree ten $64\ln B>27\ln A$. This proves all the asserted minima. [Degree-eight and degree-ten minima](the-first-switch-in-the-degree-weighted-gram-determinant.md#the-two-small-degree-computations) · [Mossinghoff, Rhin and Wu, degree minima](https://doi.org/10.1080/10586458.2008.10128872)

## The five remaining degrees for the unlogged ratio

For the earlier optimization $n^3(R(P)-1)$ the octic trial is $b=27(A-1)=21.05\ldots$. A computation through degree $104217$ previously sufficed. Any improvement or tie beyond the octic and its reflection now has to occur in **degree 56, 58, 60, 62 or 64**. In these degrees it must have $M\le\sqrt{1+b/216}<1.048$. The signature estimate in the [subsequent proof](the-exact-cubic-logarithmic-gram-margin-in-all-signatures.md) excludes these five degrees as well. [Previous cutoff for the unlogged ratio](which-weighted-determinant-margins-have-a-finite-degree-search.md#the-best-weighted-constant-is-a-finite-rational-optimization)

Here is the radial refinement for this computation. Write $G_m(N,r)$ for the squared volume of the derivative columns at a node of modulus $r$. Its expansion in squared minors has positive coefficients in powers of $r$, so $y\mapsto\ln G_m(N,e^{jy})$ is convex. Reflection of the selected row indices around $(N-1)/2$ preserves the squared binomial minors, since the binomial determinant in the selected indices is their Vandermonde divided by $\prod_{i<m}i!$. Hence

~~~math
            G_m(N,e^{jy})=e^{2jm(N-m)y}G_m(N,e^{-jy}).
~~~

For $0<r<1$ one also has $G_m(N,r)\le(1-r^2)^{-m^2}$. To see this, extend the row selection to all $0\le l_1<\cdots<l_m$. Dividing the two ordinary power alternants by their Vandermondes and using infinite Cauchy–Binet gives the Cauchy sum $\prod_{i,j}(1-x_i y_j)^{-1}$. Indeed the sum before division is the determinant with entries $\sum_{l\ge0}(x_i y_j)^l=(1-x_i y_j)^{-1}$. Setting all $x_i$ and $y_j$ equal to $r$ by continuity gives the infinite sum of squared binomial minors weighted by $r^{2\sum(l_i-i+1)}$, proving the bound.

Suppose $H\le h$ for a trial height $h>0$. The vector of log moduli $\ln|\alpha_i|$ is majorized by $(h,0,\ldots,0,-h)$, since it has sum zero and the sum of all positive entries is $H$. Convexity bounds the log volume by its value on that last vector. Relative to the upper determinant bound leading to (1), this subtracts at least twice

~~~math
       W=\sum_{j\in S}\max\left(0,\ \ln G_{m_j}(N,1)
                            +m_j^2\ln(1-e^{-2jh})\right)
~~~

when using $h$ in the power factor. Use the explicit squared norms on the grid to compute $G_{m_j}(N,1)$. Thus if the right side of (1) plus $W/(NU)$ exceeds $h$, the assumption $H\le h$ is impossible.

At $66\le d\le128$ take $h=\ln(1+b/343)/2$. In order of the exponents $1,5,7,11,13,17,19,23,29,31,37$ use multiplicities $22,1,3,4,4,4,4,3,2,2,1$. Poitou's table gives root discriminant lower bounds $14.39,14.91,15.73,16.48,17.05$ from degrees $56,64,80,100,120$ respectively. The radial comparison excludes all these polynomials. From $n=8$ through $17$ use the unrefined (1) on each dyadic interval, substituting the largest degree into $N$ and the smallest into the lower discriminant bound. Use the previously given profiles, then $(10,26)$ for the last four intervals. Beyond degree $2^{17}$, Voutier gives $2n^3 H\ge(\ln\ln d/\ln2)^3/2>b$. The degree-eight and degree-ten optima and the bound $M>7/6$ from degree 12 through 54 finish the exclusions. [Complete interval certificate](verify_confluent_logarithmic_degree_cutoff.py)

In each of the five surviving degrees a competing polynomial must also have field root discriminant **below 26**. In the radial comparison take $h=\ln(1+b/216)/2$, $\delta=\ln26$, the exponents from the degree-56 profile and the multiplicities $17,1,2,3,3,3,3,2,1,1$. The certificate excludes every degree from 56 through 64. This computes the exact unlogged minimum $27(A-1)$ for every admissible unit whose trace field $\mathbb Q(\alpha+\alpha^{-1})$ is totally real, including **all Salem polynomials**. Indeed this trace field has degree $d/2$ by reciprocity, and in the five possible degrees $d/2=28,\ldots,32$ its unconditional root discriminant exceeds 26. The relative discriminant formula gives at least the same root discriminant in $K$. The octic trial itself has totally real trace field. [Martinet's unconditional bounds as tabulated by Voight](https://github.com/sagemath/sage/blob/develop/src/sage/rings/number_field/totallyreal.pyx) · [Radial comparisons](verify_confluent_logarithmic_degree_cutoff.py)

## What the degree generating function counts

Let $e_d$ count the admissible polynomials of degree $d$, excluding the trial octic and its reflection, for which $n^3(R(P)-1)\le b$, with $n=\lceil\log_2 d\rceil$ and $b=27(A-1)$. The preceding bounds give the exact form

~~~math
  \sum_{d\ge8}e_d z^d=z^{56}(e_{56}+e_{58}z^2+e_{60}z^4+e_{62}z^6+e_{64}z^8).
~~~

Each of these five coefficients is a finite integer count. Write $A=u/v$ with $u,v$ positive integers. In all five degrees $n=6$, and the test for the coefficient becomes the single integer comparison

~~~math
       8v\,\Delta_{d^2}(P)\ \le\ (u+7v)\,\Delta_{d^2-1}(P).
~~~

Indeed $216(R-1)\le27(A-1)$ is equivalent to $8R\le A+7$. A polynomial with $M(P)<1.048$ has each coefficient in position $i$ bounded in magnitude by $1.048\binom di$, by expanding in its roots. Thus the five coefficients have explicit finite search spaces. All five coefficients equal zero by the [trace-field and paired-column estimate](the-exact-cubic-logarithmic-gram-margin-in-all-signatures.md).

For a fixed margin $\epsilon>0$, let $f_d$ instead count admissible polynomials with $R(P)\le1+\epsilon$. An effective coefficient bound $f_d\le Cq^d$ with $0<q<1$ would eliminate every degree $d>\ln C/\ln(1/q)$ by integrality. Equivalently, a proved bound $\sum f_d r^d\le C$ at one explicit $r>1$ would give $f_d\le C r^{-d}$. The five-coefficient identity uses a margin $b/n^3$ tending to zero. A fixed positive margin eventually exceeds it, so that identity leaves the high-degree coefficients $f_d$ undetermined.
