# Total positivity of binary counts at orders proportional to the reciprocal rate

## A growing matrix in the prime cycle

Let $p$ be an $n$-bit prime and $x$ a multiplier of order at least $n$ modulo $p$. Minimize the natural log count per site

~~~math
         s=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|
~~~

over these pairs. Use any winner and set $L=\ln(1/s)$. For a prime $q$ with

~~~math
                  \frac1{sL}\le q\le\frac2{sL}
~~~

write $B(v)$ for the number of subsets of $[0,n)$ whose powers of $x^q$ sum to $v$. Take $Y$ to be the sum of a uniform subset, so $\Pr(Y=v)=B(v)/2^n$. Define

~~~math
            D_0(j)=1,\qquad
            D_k(j)=\det\big(B(Y+j+i-l)\big)_{0\le i,l\lt k}.
~~~

**Theorem.** Suppose uniform exponential growth fails. Use the [retained widths and minimizing pairs](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands), omitting bands whose indices have finite reciprocal sum. For every fixed $`0<\epsilon<1`$ there are constants $\delta,c>0$ such that, for every sufficiently large retained width, uniformly in the winner and prime $q$ above, the following conclusions hold with probability at least $1-e^{-cL}$. Put $J=\lfloor\delta L\rfloor$.

* The matrix $`(B(Y+i-l))_{|i|,|l|\le\lfloor J/2\rfloor}`$ is **strictly totally positive**. Every square minor with rows and columns in increasing order is positive.
* For $1\le k\le J$ and $`|j|\le J-k`$,

~~~math
       \boxed{\displaystyle
          \ln\frac{D_k(j)^2}{D_k(j-1)D_k(j+1)}
                   =(1\pm\epsilon)\,8kqs.}                            \tag{1}
~~~

The notation $1\pm\epsilon$ means a factor between $1-\epsilon$ and $1+\epsilon$. All determinants in (1) are positive. In particular for $`|j|\le J-1`$ the ratio of consecutive counts satisfies

~~~math
 \ln\frac{B(Y+j+1)}{B(Y+j)}
       =\ln\frac{B(Y+1)}{B(Y)}-(1\pm\epsilon)\,8qs\,j .
~~~

The theorem allows choosing the minor after seeing $Y$. The [earlier curvature theorem](../2026-12-20/the-curvature-of-ordinary-subset-counts-on-a-growing-box.md#a-test-on-one-circle-of-integers) gave every **fixed** order on a window proportional to the inverse square root of the rate. Both the window and the allowed order here are proportional to $1/(qs)$.

### A sufficient lower bound

Use the [dyadic convention and small-rate alternative](the-number-of-small-binary-sumsets-below-the-growth-scale.md#a-sufficient-inequality-entirely-in-the-prime-cycle). At $n=2^j$ on a set of indices with divergent reciprocal sum it suffices to prove the following for all large $j$. Either $s$ is bounded below by a fixed positive constant, or some winner and some prime $q$ in the displayed range satisfy, for $R=\lfloor L/\ln L\rfloor$ and $L>2$,

~~~math
 \boxed{\displaystyle
   \Pr\big\{(B(Y+i-l))_{|i|,|l|\le R}
       \text{ has a nonpositive minor}\big\}\ \ge\ e^{-L/\ln L}.}      \tag{2}
~~~

Indeed $s\to0$ under failure, so $R=o(L)$ and the probability in (2) is then at most $e^{-cL}$ at every sufficiently large retained width. The same implication holds for failure of (1) by any fixed relative tolerance on $`k+|j|\le R`$. These positive lower bounds are open.

## The algebraic statement behind the count estimate

Let $\beta$ be a nontorsion algebraic unit of degree $d$ and log measure $h$, and set $a=1-e^{-2h}$. For now use the same $B,Y,D$ for counts and sums at $\beta$ itself. Suppose $a\to0$ and

~~~math
                            d\ln(6n)/n\le e^{-1/a}.                   \tag{3}
~~~

We prove both conclusions with $J=\lfloor\delta/a\rfloor$, exceptional probability at most $e^{-c/a}$ and $4ak$ in place of $8kqs$. All constants may depend on $\epsilon$ alone.

The principal input is the [exponential approximation for the first sign](exponential-accuracy-for-predicting-a-bit-of-a-binary-sum.md). We need control of its polynomial at translated sums. After extracting a derivative estimate, we propagate the count ratios to determinants using the Desnanot–Jacobi identity. The dependence on the size of the determinant is essential in both steps.

## Translating the polynomial

Use the real space $V$ spanned by the real and imaginary parts of $`(z^i)_{i\ge0}`$ for contracting conjugates $z$, with orthogonal projection $\Pi$ and vectors $`r_i=\Pi e_i`$, $`v=r_0`$. Then $`\sum r_i r_i^*=I_V`$ and $`\|r_i\|^2\le\|v\|^2=a`$. Let $`X_i`$ be independent fair signs and $G$ an independent standard normal vector on $V$. Put

~~~math
 U=\sum_{i\ge0}r_i X_i,\qquad U_s=sU+\sqrt{1-s^2}\,G .
~~~

In this section $s$ is a Taylor variable. Write $`q_s`$ for the density of $`U_s-sv X_0`$ and define

~~~math
    f_k(y)=[s^k]\tfrac12\{\ln q_s(y-sv)-\ln q_s(y+sv)\},\qquad
    F(y)=\sum_{k=1}^{2N} f_k(y).
~~~

Here $[s^k]$ is a Taylor coefficient at zero. Even coefficients vanish and $`f_1(y)=\langle v,y\rangle`$. If $`M(Y)=\mathbb E[X_0\mid Y]`$ for $`Y=\sum_{i<n}(1+X_i)\beta^i/2`$, the [score bound (9) and the tangency argument](exponential-accuracy-for-predicting-a-bit-of-a-binary-sum.md#transfer-to-the-actual-finite-posterior) give, with $`N=\lfloor c_0/a\rfloor`$ for any sufficiently small fixed $`c_0>0`$,

~~~math
           \mathbb E|M(Y)-\tanh F(U)|^2\le e^{-c_1/a}.               \tag{4}
~~~

Indeed that argument bounds the squared distance to $\tanh F(U)$ by twice the gap between the information in $Y$ and $`\mathbb E[X_0 F(U)-\ln\cosh F(U)]`$. The upper bound on the information is $h+O(d\ln(6n)/n)$, and we use (3). The constant $`c_1>0`$ may depend on $`c_0`$.

### Derivative bound

For each fixed small $\eta>0$ we can choose $`c_0>0`$ and then $`r_*>0`$ sufficiently small that, with probability at least $`1-e^{-c_2/a}`$,

~~~math
    \mathcal F(t)=F(U+t v/a),\qquad
    \sup_{|t|\le r_*}|\mathcal F(t)|\le1/4,\qquad
    \sup_{|t|\le r_*}|\mathcal F'(t)-1|\le\eta .                     \tag{5}
~~~

The suprema are over the complex disk. We give the coefficient count since (4) alone does not imply (5).

For odd $k\ge3$, let $`f_{k,r}(y)=[x^r]f_k(y+xv)`$ with $0\le r\le k$. For even $m\ge2$ and $m k a$ sufficiently small we claim

~~~math
 \boxed{\displaystyle
   \|f_{k,r}(U)\|_m
       \le C^k a^r (C m k a)^{\max(0,(k+1-2r)/4)} .}                \tag{6}
~~~

We detail the changes to the [connected contraction expansion](exponential-accuracy-for-predicting-a-bit-of-a-binary-sum.md#counting-the-contractions-through-order-proportional-to-the-reciprocal-of-the-log-measure). In the log moment generating function of $`q_s`$ relative to the standard Gaussian, the terms are

~~~math
     -\tfrac12 s^2\langle v,\xi\rangle^2+
       \sum_{l\ge2}\frac{\kappa_{2l}}{(2l)!}s^{2l}
                    \sum_{i\ge1}\langle r_i,\xi\rangle^{2l},
~~~

where $`\kappa_j`$ is the $j$-th cumulant of a fair sign. Each occurrence of a term is a vertex with as many legs as the degree in $\xi$. Exponentiation gives the density ratio coefficients by replacing products of the $\xi$ coordinates with their Gaussian Hermite tensors in $y$. These tensors expand by choosing disjoint pairs of legs, contracted with negative inner products, and one $y$ per unpaired leg. Taking the log keeps the pairings connecting all vertices, with the factor $1/b!$ for $b$ ordered vertices. This follows from the exponential formula since weights factor over components. Terms coming from the standard Gaussian density itself affect only $`f_1`$.

In one factor $`f_{k,r}`$ let $b$ count the density vertices, $`b_0`$ those of degree at least four, $e$ the internal pairs and $t\ge1$ the legs shifted by $\pm sv$. These shifts occur because the difference of log densities cancels the terms with no shift. The coefficient of $x^r$ uses $r$ **additional** fixed legs $v$, with no $s$ cost. If $l$ slots for $y$ remain, we have

~~~math
                k=l+2e+2t+r,\qquad e\ge b-1,\qquad
                b_0\le(k-1)/4.                                     \tag{7}
~~~

Expand $m$ such factors at $U$ and take expectations. For the remaining slots the covariance gives pairings, and higher cumulant blocks of size $2j$ contribute $`\kappa_{2j}\sum_i r_i^{\otimes 2j}`$. Write $p$ for the total number of slots in these higher blocks, $`b_1`$ for the number of such blocks, $`B_0`$ for the sum of the $`b_0`$ over factors, and $l'$ for the total number of remaining slots. Merge all fixed vectors into one distinguished vertex. Each factor has at least one fixed leg and was connected before the moment expansion. Thus the result is connected, with even degrees and total degree $m(k+r)+p$. The [rooted contraction bound (4)](exponential-accuracy-for-predicting-a-bit-of-a-binary-sum.md#a-bound-on-contractions-with-one-distinguished-vertex) bounds its magnitude by

~~~math
           a^{mr+E},\qquad E=\frac{m(k-r)+p}{2}-B_0-b_1 .
~~~

Here every fixed vector has norm at most $\sqrt a$. Since $`b_1\le p/4`$ and $`e+t\ge b_0`$, (7) gives $E\ge0$ and $E\ge m(k+1-2r)/4$.

Put $D=4mk$. At each density factor all choices and absolute coefficients, before contracting the vectors, cost at most

~~~math
                C^k\, k^e/b!\le C'^k D^{e-b+1}
                    \le C'^k D^{(k-r-l)/2-b_0}.
~~~

Indeed the ordered degree lists are counted by compositions, $`|\kappa_j|/j!\le C^j`$, the choices of paired and shifted slots cost at most exponential factors, and the matchings cost at most $k^e$. Use $k^b/b!\le e^k$ and connectedness. For the moment expansion we can choose the $p$ slots and pair the others at cost at most $C^D D^{(l'-p)/2}$. Ordering the higher blocks and then dividing by $`b_1!`$ bounds their total weight by $`C^D p!/b_1!\le C^D D^{p-b_1}`$, since the cumulants cancel the factorials of block sizes up to exponential factors. Altogether the numerical cost is at most $C^D D^E$ for given counts. Summations over counts and divisions between factors cost at most another $C^D$. Thus after removing $a^{mr}$ the bound is $C^D (Da)^E$, which proves (6) by taking $m$-th roots.

Take $m=2\lceil N/k\rceil$ in (6), so $2N\le mk\le6N$. By Markov's inequality, except on a set of probability $O(N^2 2^{-2N})$, simultaneously for all $k,r$ above with $k\le2N$,

~~~math
       a^{-r}|f_{k,r}(U)|
            \le (2C)^k (6C c_0)^{\max(0,(k+1-2r)/4)}.
~~~

For $`r<k/4`$ the exponent is at least $k/8$, so even summing with weights $1+r$ is arbitrarily small for $`c_0`$ small. For $r\ge k/4$ the exponent of $`|t|`$ after taking one derivative is at least $k/4-1$. For $k\ge5$ these terms are summably small when $`r_*`$ is small. At $k=3$ the only term with $r\ge1$ is $r=1$ and the exponent in (6) is positive. The contribution of $`f_1`$ is $\langle v,U\rangle+t$, where the first term is a sign sum of variance $a$ and has probability at most $2e^{-c/a}$ of exceeding $1/16$ in absolute value by the elementary exponential moment bound for signs. This proves (5).

## Count ratios across the whole interval

Use (5) with $\eta$ small in terms of $\epsilon$. The finite projected sum $`U^{(n)}=\sum_{i<n}r_iX_i`$ is determined by $Y$. If $Y+j$ has a representation then its finite projection equals $U^{(n)}+2jv$. Indeed the polynomial of the difference of the binary words reads the integer $j$ at every contracting conjugate by applying the embeddings. Use the same independent tail in both projections.

Write $`B_j=B(Y+j)`$ and $`M_j=M(Y+j)`$, the mean of the first sign conditional on that reading whenever $`B_j>0`$. Splitting the first bit gives the exact identity

~~~math
                 B_j(1-M_j)=B_{j+1}(1+M_{j+1}),                    \tag{8}
~~~

where each side is twice the number of representations of $Y+j$ without the first position. Interpret a term at a zero count as zero.

Fix $b>0$ sufficiently small that by (4) the probability of $`|M_0-\tanh F(U)|>e^{-b/a}`$ is at most $e^{-2b/a}$. For each integer $j$ the event

~~~math
   B_j\ge4^{-|j|}B_0,\qquad
           |M_j-\tanh\mathcal F(2aj)|>e^{-b/a}
~~~

has probability at most $`4^{|j|}e^{-2b/a}`$. To see this, change variables from $Y$ to $Y+j$ at fixed independent tail, using the projection identity and comparing the masses $`B_0/2^n`$ and $`B_j/2^n`$.

Choose $\delta>0$ sufficiently small, with further decreases allowed below. Take $J=\lfloor\delta/a\rfloor$ and require $`2\delta<r_*/2`$ and $`\delta\ln4<b/2`$. By a union bound and (5), except with probability at most $`e^{-c_3/a}`$ we have (5) and none of these events occurs on $`|j|\le J`$. Inducting from zero in both directions now shows

~~~math
       B_j\ge4^{-|j|}B_0,\qquad |M_j|\le1/2,\qquad
              |M_j-\tanh\mathcal F(2aj)|\le e^{-b/a}.
~~~

Indeed a mean of magnitude at most $1/2$ forces each adjacent count to be at least a quarter of the current one by (8). The estimate (5) keeps the comparison value away from the endpoints.

Set $`\Delta_a f(z)=f(z+a)+f(z-a)-2f(z)`$. Define the analytic function

~~~math
   \Gamma_1(z)=\mathcal F(2z+2a)-\mathcal F(2z-2a)
                   -\Delta_a\big(\ln\cosh\mathcal F(2z)\big).
~~~

Here the second difference acts on the whole function of $z$, and we use the log analytic near zero. From (8) and $\ln(1\pm\tanh x)=\pm x-\ln\cosh x$,

~~~math
    \left|\ln\frac{B_j^2}{B_{j-1}B_{j+1}}-\Gamma_1(aj)\right|
                     \le C e^{-b/a}\qquad (|j|\le J-1).              \tag{9}
~~~

On $`|z|\le r_*/4`$, the first difference in $`\Gamma_1`$ is within $4\eta a$ of $4a$, and the second difference is $`O_{r_*}(a^2)`$ by (5) and Cauchy's estimate for the second derivative. This proves in particular the desired curvature estimate for counts themselves.

## Maintaining curvature through many determinants

For $k\ge1$ write $`\gamma_k(j)=\ln(D_k(j)^2/(D_k(j-1)D_k(j+1)))`$ when these determinants are positive. Put $`\gamma_0=0`$. The Desnanot–Jacobi identity applied to the first and last rows and columns gives

~~~math
             D_{k+1}(j)D_{k-1}(j)
                      =D_k(j)^2(1-e^{-\gamma_k(j)}).                 \tag{10}
~~~

In particular positive curvature produces a positive determinant of the next order. Taking second differences of the log in (10) gives

~~~math
    \gamma_{k+1}=2\gamma_k-\gamma_{k-1}
                      -\Delta_1\ln(1-e^{-\gamma_k}).                \tag{11}
~~~

We first solve this recurrence on the real variable $z$ with step $a$ and initial data $`\Gamma_0=0`$ and $`\Gamma_1`$ as above. Denote this solution by $`\Gamma_k(z)`$ and write $`\Gamma_k=4ak(1+g_k)`$ for positive $k$. Summing the recurrence twice gives

~~~math
 \begin{aligned}
       g_r(z)&=g_1(z)-\frac1{4ar}\sum_{k\lt r,\ k\ge1}
                 (r-k)\Delta_a\Psi_{4ak}(g_k(z)),
       \\ \Psi_t(u)&=\ln\frac{1-e^{-t(1+u)}}{1-e^{-t}} .
 \end{aligned}                                                       \tag{12}
~~~

We prove that for $1\le r\le J$, on $`|z|\le r_*/8-(r-1)a`$, the solution is well defined with $`|g_r|\le\epsilon/4`$, decreasing $\delta$ sufficiently. The factor $r-k$ in (12) is useful because a second difference costs two derivatives.

### A power series bound for the recurrence

Write $f\preceq g$ for a bound coefficient by coefficient in power series with nonnegative coefficients. Let $`M_r(X)`$ have coefficients

~~~math
        [X^l]M_r=\sup_{|z|\le r_*/8-(r-1)a,\ z\ \mathrm{real}}
                           \frac{|g_r^{(l)}(z)|}{l!}.
~~~

Cauchy's estimates on the initial disk give $`M_1\preceq G(X)=\alpha/(1-X/R)`$ with $`R=r_*/8`$ and $\alpha=2\eta$ for small $a$. We take $\alpha$ sufficiently small in terms of $\epsilon$ and absolute constants. The Taylor coefficients in $u$ of the functions $`\Psi_t`$ for $`0<t\le1`$ are bounded in absolute value by those of a common series $\Psi(u)=C u/(1-Cu)$ with absolute $C\ge1$. Indeed the ratios in (12) are analytic and near one uniformly near zero, including the limit $1+u$ at $t=0$.

For the positive series we have, as long as the previous constant terms stay small,

~~~math
       M_r\preceq G+\frac a{4r}\sum_{k\lt r,\ k\ge1}
                             (r-k)\partial_X^2\Psi(M_k).             \tag{13}
~~~

To verify this, the Taylor series of each composition at a point is bounded termwise by composing the positive series. The second difference of a derivative is bounded by $a^2$ times the supremum of its second derivative on the interval enlarged by $a$. This enlarged interval is available at every preceding step. In particular the bound is recursive and requires no complex extension of $`g_k`$ to a fixed disk through all the steps.

We give details of a series closing (13). Choose $\sigma=R/2$ and a sufficiently large $B$ depending on $R$ and the absolute constants. Let

~~~math
 \begin{aligned}
     H(X,y)&=G(X)+\sum_{m\ge1}H_m(X)y^m,
     \\ H_m(X)&=\frac{\alpha B^m}{(m+1)^2}
                         (1-X/\sigma)^{-(3m-1)} .
 \end{aligned}
~~~

We claim for $m\ge0$ that

~~~math
   \partial_X^2[y^m]\Psi(H)
      \preceq C_R \alpha B^m(1-X/\sigma)^{-(3m+2)}.                  \tag{14}
~~~

For $m=0$ this follows by Cauchy's estimate for the coefficients of $(\Psi(G))''$ since $G$ is small on $`|X|\le3R/4`$. For $m\ge1$ expand $\Psi$ about $G$. For each $j\ge1$ the coefficient series $\Psi^{(j)}(G)/j!$ is bounded by $`C_1^{j+1}/(1-X/\sigma)`$ by the same disk estimate, with an absolute $`C_1`$. A product of $j$ terms $`H_{m_i}`$ with $`m_i\ge1`$ and sum of indices $m$ has denominator power $3m-j$. Also,

~~~math
       \sum_{\substack{m_i\ge1\\\sum_{i=1}^j m_i=m}}
                   \prod_{i=1}^j (m_i+1)^{-2}
                 \le C_2^{j-1}(m+1)^{-2}.
~~~

For two factors split the sum at $m/2$ and use convergence of the sum of reciprocal squares. Iteration gives the displayed estimate. Thus for $\alpha$ small enough, summing over $j$ gives a bound by a constant times $\alpha B^m(m+1)^{-2}(1-X/\sigma)^{-3m}$. Differentiating the positive series twice proves (14).

Finally for $m\ge0$,

~~~math
      \frac{a}{4r}\sum_{1\le k\lt r}(r-k)(ak)^m
                       \le C_3\frac{(ar)^{m+1}}{(m+1)^2}.
~~~

This is immediate at zero. For positive $m$ use $(k/r)^m\le e^{-m(r-k)/r}$ and $`\sum_{l\ge1}l e^{-ml/r}\le (r/m)^2`$. The last inequality follows from $2\sinh(x/2)\ge x$.

Insert $H(X,ak)$ for each $`M_k`$ on the right of (13) and use (14) and this sum. At order $(ar)^{m+1}$ the result is bounded by $`H_{m+1}`$ provided $`B\ge4C_3 C_R`$, because $3(m+1)-1=3m+2$. Thus $`M_r\preceq H(X,ar)`$ by induction. These substitutions are convergent near $X=0$ if $`B\delta<1/2`$. In particular $`|g_r|\le H(0,ar)\le2\alpha`$ uniformly, so the smallness hypotheses in (13) hold at every step and the asserted bound follows.

### Passing back to integer counts

We reduce $\delta$ again, requiring $`2\delta<R`$. For $1\le k\le J$ compare $`\gamma_k(j)`$ and $`\Gamma_k(aj)`$ on $`|j|\le J-k`$, writing $`E_k`$ for the supremum of the absolute error there and $`E_0=0`$. The corresponding real interval lies within the one used above. We have $`E_1\le C e^{-b/a}`$. If $`E_k\le ak`$ then $`\gamma_k\ge2ak`$, so (10) gives $`D_{k+1}>0`$ throughout $`|j|\le J-k`$. The derivative of $\ln(1-e^{-x})$ is at most $1/x$ for $x>0$. Hence (11) yields for $`k<J`$,

~~~math
             E_{k+1}\le \frac{C_4}{ak}\max(E_k,E_{k-1}).
~~~

Here $`C_4`$ is absolute and the factor is at least one. The product of the first $J$ factors is at most

~~~math
     \frac{(C_4/a)^J}{J!}
           \le\exp\left(\frac{\delta}a\ln(e C_4/\delta)\right).
~~~

Use $J!\ge(J/e)^J$ and monotonicity of the exponent in $aJ$ for small $\delta$. Take $\delta$ so small that $`\delta\ln(e C_4/\delta)< b/2`$. This proves inductively that every error is at most $C e^{-b/(2a)}$, closing the positive determinant argument up to $`D_{J+1}(0)`$. In particular $`|\gamma_k/(4ak)-1|\le\epsilon`$ on the stated ranges.

### From consecutive to arbitrary rows and columns

All square minors on consecutive rows and columns of the indicated Toeplitz matrix are now positive. We recall why this is enough. In any rectangular matrix with $k$ columns and at least $k$ rows, suppose for $1\le l\le k$ that all minors on the first $l$ columns and any $l$ consecutive rows are strictly positive. We claim that all minors on the full $k$ columns are strictly positive. The claim holds at $k=1$. Divide each row by its first entry, now making the first column constant one. Take differences of successive rows, later minus earlier, and remove the first column. The new matrix with $k-1$ columns satisfies the same hypothesis, since its indicated determinants are consecutive determinants of the normalized matrix by row subtraction. By induction all its full-column minors are positive. For any $k$ selected rows of the normalized matrix, subtract each selected row from the next, starting at the bottom. Expanding in the first column now gives the determinant of sums of successive differences over disjoint ordered intervals. Multilinearity expresses it as a nonempty sum of positive determinants. This proves the claim.

Apply the claim first with each consecutive column block to obtain arbitrary rows and consecutive columns. Then take the transpose of each submatrix formed by any chosen rows and all columns and apply the claim again. This proves strict total positivity, completing the algebraic statement.

## The same matrix test in many directions at once

We strengthen both the algebraic and prime statements. In the notation of the prime theorem, after decreasing $\delta,c$ the two conclusions hold simultaneously with the counts $B(Y+j)$ replaced by

~~~math
        B\left(Y+\sum_{i=0}^J u_i (x^q)^i+j(x^q)^l\right)
              \qquad \left(u\in\mathbb Z^{J+1},
                       \ \|u\|_1\le J,\quad 0\le l\le J\right).         \tag{15}
~~~

In particular the support contains all the indicated translates with $`|j|\le J`$. The analogous algebraic assertion holds under (3), replacing $x^q$ by $\beta$ and $J$ by $\lfloor\delta/a\rfloor$. We prove it before reducing to the prime.

### Forcing the earlier bits to be zero

Put $D=2J$. For $0\le r\le D$ let $`C_r(z)`$ count representations of $z$ with bits before $r$ all zero, and let $`M_r(z)`$ be the conditional mean of sign $r$ among them when $`C_r(z)>0`$. Thus $`C_0=B`$. We have

~~~math
    C_{r+1}(z)=C_r(z)(1-M_r(z))/2
              =C_r(z+\beta^r)(1+M_r(z+\beta^r))/2 .                  \tag{16}
~~~

Use the zero convention of (8). The sum with law $`C_r(z)/2^{n-r}`$, divided by $\beta^r$, has the original distribution with length $n-r$. Since (3) implies $D=o(n)$, the proof of (4) works uniformly with those lengths and unchanged $N$, decreasing $`c_1`$ if necessary.

For each $r$ use an independent tail of signs after the normalized finite sum of length $n-r$. Write $`U_r(z)`$ for the resulting projected random vector at the normalized reading $z/\beta^r$. For fixed $r$ use the same tail at every $z$. Under the law $`C_r(z)/2^{n-r}`$ the vector has the law of $U$. For $r\le l\le D$ consider the score

~~~math
           F(U_r(z)+t r_{l-r}/a)
~~~

where $`r_{l-r}=\Pi e_{l-r}`$. Estimate (5) still applies to this function, replacing the derivative target one by $`\langle v,r_{l-r}\rangle/a`$, of magnitude at most one. Indeed all the $r$ additional fixed legs in the coefficient estimate (6), there using $r$ as a derivative order, may be any one fixed vector of norm at most $\sqrt a$. The contraction bound allows different fixed vectors at the distinguished vertex. In the special case $r=l$ the derivative target is still one.

For $u\in\mathbb Z^{D+1}$ with $`\|u\|_1\le D`$ put $`z(u)=Y+\sum_{i=0}^D u_i\beta^i`$. We claim that except with probability at most $`e^{-c_5/a}`$, simultaneously for all these $u,r,l$, whenever $`C_r(z(u))\ge4^{-3D}B(Y)`$ we have the indicated disk bounds and

~~~math
                   |M_r(z(u))-\tanh F(U_r(z(u)))|\le e^{-b/a}.       \tag{17}
~~~

In fact under the law $`C_r(z)/2^{n-r}`$ the exceptional probability for each tested direction is exponentially small by (4) and (5), with $b$ adjusted as necessary. At fixed $u$, translation $Y\mapsto z(u)$ is injective. On the stated count restriction the change of measure to the law of $Y$ costs at most $4^{3D}$ since $`B(Y)/2^n\le 4^{3D} C_r(z(u))/2^{n-r}`$. There are at most $2^{D+1}\binom{2D+1}D$ choices of $u$ by counting absolute values then signs. Thus a sufficiently small fixed $\delta$ gives the claim by the union bound.

On this event every such $u,r$ actually satisfies the count restriction. Starting with $B(Y)$ and forcing zeros by (16) costs at most a factor four per bit as long as the restriction holds, since the means are at most $1/2$ in magnitude. In particular $`C_D(Y)\ge4^{-D}B(Y)`$. Now perform the translations for $u$ in **decreasing** order of exponent. Starting at $r=D$, for each unit step in direction $\pm\beta^r$ the new $`C_r`$ is at least one quarter of its old value by (16). On moving to a smaller exponent $r$ the count can only increase at the same reading. There are at most $D$ steps of translation and every intermediate translation remains in the tested family. Thus $B(z(u))\ge4^{-2D}B(Y)$. Forcing any prefix of length at most $D$ to zero now proves the restriction for every pair $u,r$.

### The correction to the curvature

Take a center $`z_0=Y+\sum_{i=0}^J u_i\beta^i`$ as in (15), with direction $\beta^l$. Write $`z_j=z_0+j\beta^l`$ for $`|j|\le J`$. These all belong to the preceding family. For $r\le l$ the projected vectors at $`z_j`$ and $`z_0`$ differ by $`2j r_{l-r}`$ by the embedding identity. Thus (17) on these readings uses the one analytic function

~~~math
        \mathcal F_r(t)=F(U_r(z_0)+t r_{l-r}/a)
~~~

at $t=2aj$. The count $`C_l`$ has the curvature estimate (9) with $`\mathcal F_l`$ by (16), since the normalized direction in that case is one. To restore the full count, use

~~~math
  \ln B(z_j)=\ln C_l(z_j)
                -\sum_{r\lt l}\ln\big((1-M_r(z_j))/2\big).
~~~

The analytic comparison function for the log in each summand is

~~~math
       A_r(z)=-\ln2-\mathcal F_r(2z)-\ln\cosh\mathcal F_r(2z).
~~~

The error at $z=aj$ is $O(e^{-b/a})$. On the complex disk $`|z|\le r_*/4`$, each $`\Delta_a A_r`$ is $`O_{r_*}(a^2)`$ by Cauchy's estimate on a slightly larger disk. The total analytic correction to $`\Gamma_1`$ is therefore $`\sum_{r<l}\Delta_a A_r=O_{r_*}(\delta a)`$, and the accumulated error in (9) remains exponentially small. By taking $\eta$ small and then $\delta$ small, the same initial majorant in (13) holds with the required tolerance. The rest of the determinant argument applies unchanged. This proves the simultaneous algebraic assertion. All final claims concern counts alone, so the auxiliary random tails can be forgotten.

## Reduction to the prime cycle

Under failure of uniform growth use the [degree estimate (4)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) and the [field index formula (7)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted). The minimizing input lifts to a nontorsion algebraic unit $\alpha$ of degree $d$ with

~~~math
                   \ln M(\alpha)\sim s,\qquad
                   d\ln(6n)/n\ll s^{13/12}.
~~~

For the odd prime $q$ used here, the index at $\alpha^q$ divides $\gcd(q,2(q-1))=1$. Hence $\beta=\alpha^q$ has degree $d$, $h\sim qs$ and $a\sim2qs$. In particular $1/a\le (1+o(1))L/2$ and (3) holds. All comparisons of binary sums differing by integer combinations of the $n$ powers with sum of absolute coefficients $O(L)$ are preserved by reduction. Indeed $L=O(\ln n)$ from $ns\ge\ln2$, so any nonzero such difference has absolute norm at most $`(2n)^d e^{nh}<p`$ for large $n$. Reduction to zero would make that norm divisible by $p$.

Apply the algebraic statement with tolerance $\epsilon/2$. Since $1/a\ge(1-o(1))L/4$, the interval contains the required one after decreasing $\delta$, and the exceptional probability is at most $e^{-cL}$ with a smaller constant $c$. Replacing $4ak$ by $8kqs$ now gives (1), completing the proof.

## Which short relations could affect the test?

All the centers in (15) for distinct $u$ are distinct for large retained widths. More strongly, no nonzero integer relation on the $n$ powers of $x^q$ can have sum of absolute coefficients at most $4J$. In fact the [exponent gcd at a minimizing lift](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted) is one. By the [one-digit theorem (1)](one-base-digit-common-to-all-short-relations.md#which-digit-must-change), a minimal relation on powers of $\alpha$ at this coefficient budget must have two exponents in different classes modulo $q$, since $q\gg1/(sL)$ and $J=O(L)$. A relation at $\beta=\alpha^q$ would supply a minimal one with all exponents divisible by $q$. The norm comparison above transfers the exclusion to the prime cycle.

Consequently repeated locations of centers from a locally short relation cannot supply a nonpositive minor in this family. To use (2) one can allow **any** center and direction of (15) with $J$ replaced by $R$, and any minor in the stated radius $R$. For the latter implication use the simultaneous theorem with $J\ge2R$. The required lower bound applies to the probability that at least one such defect occurs. Its proof must still account for coincidences among the full binary words.
