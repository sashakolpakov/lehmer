# A strict advance for signed ratios and a summable product

At each index $j$ let $r_j$ be the [first signed ratio](the-first-signed-ratio-equal-to-the-width.md#the-finite-test) at the integer $2^j$, capped at the word length. We prove

~~~math
 \boxed{\displaystyle
    \sum_{N\ge 3}\frac{\ln N}{N^2}
           \prod_{\substack{j\le N\\j\in K}}
               \left(1+\frac{4(j+1)\omega_j r_j}{3j\,2^j}\right)^{1/3}
                          \lt \infty .}                                  \tag{1}
~~~

Here $K$ keeps each first doubling of the selected degree, and $`\omega_j=1-d_i/d_j\ge1/2`$ for successive kept indices $`i<j`$, with $\omega_j=1$ initially. In particular the product **before** taking its cube root is $o((N/\ln N)^3)$. Substituting a pointwise big-$`O`$ bound of that order into (1) would leave a harmonic series. There is also a [summable product over every index](#a-product-over-every-index). The proof compares ordinary supports between the retained indices, then keeps a positive contribution from earlier binary sums within each word.

We also locate exponentially many realizations of the signed ratio at a width strictly below the one predicted by the linear measure term, even when the gain is smaller than the error in an estimate on the scale $d\ln d$. At every index in the case of vanishing rates we get a version with a signed numerator and a more general denominator.

## Data

Use the [degree-priced experiment](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test). Write $n=n_j=2^j$, $t_j=2\ln(2n)$. At a prime $p$ of bit length $n^2$ and a multiplier $x$ of order at least $n^2$ let $A_b(x)$ be the subset sums on $1,x,\ldots,x^{b-1}$ and $`D_b(x)=A_b(x)-A_b(x)`$. Use the least degree $`1\le k<n`$ of an integral polynomial vanishing at $x$ whose coefficient one-norm is at most $2^{k+1}$, with default $n$. Minimize $\ln|A_n(x)|$ plus $t_j$ times this degree. At any minimizing pair put

~~~math
 d=d_j=\text{selected degree},\quad S=\ln|A_n(x)|,\quad
 f_j=\frac{S+t_jd}{n},\qquad u_j=\frac{t_jd}{nf_j}.
~~~

Take $r_j$ to be the first $1\le b\le n$ where $D_b(x)\cap nD_b(x)$ contains a nonzero value, with default $n$. Begin at a sufficiently large fixed index and after keeping $i$ keep the first $`j>i`$ with $`d_j\ge2d_i`$, stopping if necessary. Write $K$ for these kept indices, use the weights $\omega_j$ from (1) and put

~~~math
                 P_N=\prod_{\substack{j\le N\\j\in K}}
                         \left(1+\frac{2t_j\omega_j r_j}{3n_j\ln n_j}\right).
~~~

Thus the summand in (1) is $(\ln N) P_N^{1/3}/N^2$. The [first ratio theorem](the-first-signed-ratio-equal-to-the-width.md#the-finite-test) says that boundedness of $P_N$ would prove uniform exponential growth in the original prime problem.

The [exact transfer and score comparison](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) supply a nontorsion unit $\alpha=\alpha_j$ of degree $d$ and log Mahler measure $H=H_j$ reducing to $x$. Write $`L_b=\ln|A_b(\alpha)|`$. We have $S=L_n$ and the selected score is also the minimum over all nontorsion units. Use

~~~math
               Y=d\ln n,\qquad M_j=S/n,\qquad \tau_j=\ln(1/H_j),\qquad
               q_j=\frac{\tau_j e^{\tau_j/3}}{j}.
~~~

If the nonincreasing rates $f_j$ have positive limit then $\sum_j u_j$ converges and $`r_j/n_j\ll u_j`$ by the same references, proving (1). For the rest of the proof take $f_j\to0$. By the [properties of these lifts](disjoint-powers-and-a-joint-count-at-all-the-retained-widths.md#every-power-preserves-degree) and the [degree lower bound for the measure](simultaneous-signed-ratios-at-the-first-doublings.md#the-transition-in-width),

~~~math
 \begin{gathered}
     H_j\to0,\qquad
     H_j+\frac{t_jd_j}{n_j}\le f_j\le H_j+\frac{3t_jd_j}{2n_j},
         \qquad H_j\gg(\ln j/j)^3,\qquad q_j\ll1 .
 \end{gathered}                                                       \tag{2}
~~~

All powers preserve degree. Also $`\sum_{j\le N}u_j\ll\ln N`$ by $`f_{j+1}\le f_j(1-u_j/4)`$, so

~~~math
                   \sum_j u_j\,\frac{\ln j}{j}\lt \infty .              \tag{3}
~~~

For instance sum on dyadic intervals of indices. All estimates allow arbitrary minimizing ties.

## A positive contribution at all sufficiently long widths

For every $b\ge Y/(4H)$,

~~~math
             \boxed{L_b\ge bH+c_1 q_jY}                              \tag{4}
~~~

with an absolute $`c_1>0`$. Indeed $q_jY=(\ln2)d H^{-1/3}\tau_j$. Use the [lower bound at fixed cardinality (5)](a-uniform-cover-by-one-binary-progression-in-every-ideal-quotient.md#preserving-volume-and-earlier-counts-together) at the unit itself. With $R=b/d$ its extra contribution after dropping the nonnegative radial term is at least an absolute constant times

~~~math
            d\min\{R^{1/4}(\ln R)^{3/4}, H^{-1/3}\tau_j\}.
~~~

By (2), $R\gg j/H\gg H^{-4/3}\tau_j$, proving (4). We will also use $L_b\ge bH$ at every width by the [small-measure support bound](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums).

### A signed numerator at every index

There exists an absolute $`c>0`$ such that for

~~~math
                b=\left\lceil (1-c q_j)\frac{Y}{H}\right\rceil
~~~

there are at least $\exp(c q_jY)$ distinct nonzero values of the following form in the original prime field,

~~~math
             U(x)=nV(x),\qquad
        \deg U\lt b,\quad U_i\in\{-1,0,1\},\quad
        \deg V\lt d,\quad \sum_i|V_i|\le 2^n .                           \tag{5}
~~~

This bound requires no comparison to a later index. The width $b$ here need not be capped at $n$. Take $c$ small enough that $1-cq_j\ge1/2$ and $c\le c_1/4$. In $O=\mathbb Z[\alpha]$ pigeonhole the distinct binary readings of width $b$ modulo $nO$, of index $n^d$. By (4) a largest fiber has log size at least $`(c_1-c)q_jY`$. Subtract one reading in that fiber. The resulting values are distinct, with signed representatives $U$ and $U(\alpha)\in nO$. Removing zero still gives the claimed count since $q_jY\to\infty$.

To check the denominator bound let $P$ be the minimal polynomial. For $`l<b`$, the one-norm of $T^l\bmod P$ is at most

~~~math
                1+\|P\|_1\,(b+1)\binom{b+d}{d}\exp(bH).
~~~

Indeed the quotient in monic division uses an initial segment of the power series of $\prod_{P(z)=0}(1-z t)^{-1}$, read in reverse. Each coefficient through order $b$ has modulus at most $\binom{b+d}{d}\exp(bH)$ by expansion. Also $`\|P\|_1\le2^d e^H`$. Thus the signed numerator's remainder has log one-norm $O(d\ln(2b)+bH)=O(Y)=o(n)$ when nonzero, using $b\ll d j^4$ and (2). Its coefficients are divisible by $n$ because the first $d$ powers give the basis of $O$. Divide by $n$ to obtain $V$. Finally a nonzero difference of two signed numerators has log absolute field norm at most $`d\ln(2b)+bH=O(Y)<\ln p`$. So all distinct readings, including zero, remain distinct after reduction.

## Bounding the product with signed digits on both sides

We first obtain a coarse upper bound for $r_j$ with an explicit leading constant. For any nontorsion unit of degree $e$ and log measure $h$, at $w\ge e$ the [power basis volume argument](../2026-12-17/discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis) gives

~~~math
     \ln|A_w|\le wh+\frac e2\ln w+
                        \frac e2\ln(\mathrm e w/e)+e\ln2 .            \tag{6}
~~~

Here $\mathrm e$ is Euler's number. For $`A_w+nA_w`$ the last term can be replaced by $e\ln(n+2)$, by thickening the integer readings by unit cells before bounding the volume. Thus for the chosen unit, at $b\asymp Y/H$ we have

~~~math
          \ln |A_b(x)+n A_b(x)|
                        \le bH+\tfrac32Y+O(d\ln j).
~~~

Indeed reduction can only reduce the count, $\ln b\le\ln n+O(\ln j)$ and $b/d\ll j^4$.

### Comparing the ordinary rates

For successive $`i<j`$ in $K$ put

~~~math
       \Delta_j=\ln(M_i/M_j),\qquad
       A=\frac{Y}{n M_j},\qquad B=\frac{2t_j\omega_jr_j}{3n\ln n},
                     \qquad \epsilon_j=\frac{\ln j}{j}.
~~~

The earlier unit gives a trial at $j$. At that unit, concatenating $n/n_i$ blocks gives log support at most $n M_i$. Thus

~~~math
        n M_j+t_j d\le n M_i+t_j d_i,\qquad
        R:= e^{\Delta_j}-1\ge\frac{t_j\omega_j}{\ln n}A .             \tag{7}
~~~

In particular $M_j$ is strictly decreasing along $K$. We claim that

~~~math
 \boxed{\displaystyle
    \ln(1+B)\le\Delta_j-c_2 q_j(1-e^{-\Delta_j})
                                         +O(\epsilon_j u_j)}          \tag{8}
~~~

for some absolute $`c_2>0`$. The cap $r_j\le n$ gives $B\le(8/9)R$ whenever $A\ge3/4$. Suppose now $`A<3/4`$. By (2),

~~~math
       1\ge H/M_j\ge1-(1+1/j)A\ge 1/5
~~~

eventually. Test at

~~~math
        b=\left\lceil(3/2-c_3 q_j+C\epsilon_j)\frac{Y}{M_j}
                                                 \right\rceil ,
~~~

with $`c_3>0`$ small enough that $3/2-c_3 q_j\ge5/4$, and $C$ a large fixed constant. Thus $b\asymp Y/H$ and $b\ge Y/(4H)$.

If $b\le n$ we can compare the support excess at $b$ with the one at $n$,

~~~math
                L_b-bH\ge(1-o(1))\,b(M_j-H).                         \tag{9}
~~~

Indeed $L_b/b\to0$ by (6). Use [the later width upper bound (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) at the unit $\alpha$, starting at width $b$. There the full gcd has log measure $h_F\ge H$ and $`X=L_b-b h_F>0`$, giving

~~~math
      L_n-nH\le n(h_F-H)+X+o(X)(1+\ln(n/b))
                   \le (1+o(1))\frac nb(L_b-bH) .
~~~

The second step uses $1+\ln v\le v$ for $v\ge1$, so the estimate is uniform even for unbounded $n/b$. Taking (9) with coefficient $3/4$, multiplying it by $4/3$ and adding $2/3$ times the excess bound (4) gives

~~~math
         2L_b\ge b(H+M_j)+(2c_1/3)q_jY .
~~~

Take $c_3\le c_1/3$ and then $C$ large enough to dominate the $O(d\ln j)$ error in the upper bound for $\ln|A_b(x)+n A_b(x)|$. Thus $2L_b$ strictly exceeds this log count. Since the binary partition agrees with the one at $x$ through width $n$, the map sending a pair of readings to their sum with weights $1,n$ is not injective, giving $r_j\le b$. This last conclusion also holds if $`b>n`$ by the cap.

By (7) it follows that, in both ranges of $A$,

~~~math
            B\le (1-c_2q_j)R+O(\epsilon_j A)
~~~

for sufficiently small absolute $c_2$, using $q_j\ll1$ and absorbing rounding by $M_j/Y=O(1/j)$. Divide $1+B$ by $1+R$ and use $\ln(1+z)\le z$. Since $A/(1+R)\ll A/(1+A)\ll u_j$ by (7) and $`f_j=M_j+t_j d/n`$, we get (8).

### Summing the gain

Write $`\sigma_j=\ln(1/M_j)`$ on $K$ and extend it to all indices by holding its last kept value constant until the next kept index. There are infinitely many kept indices under $f_j\to0$ since $d_j\to\infty$. Start sufficiently late that $\sigma_j\ge1$, and put $`Z_j=\sigma_j e^{\sigma_j/3}`$. At kept indices $`\sigma_j\le\tau_j`$ since $M_j\ge H_j$. At an increase of size $\Delta_j$ we have

~~~math
       \frac{Z_j-Z_{j-1}}{j}
                \ll q_j(1-e^{-\Delta_j}).
~~~

For $`0<\Delta_j\le1`$ use the derivative of $t e^{t/3}$, and for larger increases use $Z_{j-1}\ge0$. Elsewhere the left side is zero. Applying (8), summing by parts and using (3) yields

~~~math
 \begin{aligned}
      \ln P_N
          &\le \sigma_N+O(1)
                   -c_4\sum_{j=j_0}^N \frac{Z_j-Z_{j-1}}j
          \\ &\le \sigma_N+O(1)
                   -c_5\sum_{j=j_0}^N \frac{Z_j}{j^2}.
 \end{aligned}                                                       \tag{10}
~~~

We absorbed initial terms in the constant, with $j_0$ chosen after a kept index. The right endpoint term in summation by parts has favorable sign.

If $`\sigma_N<\ln N`$ the summand of (1) is $O((\ln N)N^{-5/3})$. Otherwise, setting $`x_j=Z_j/j^2`$, the summand is at most

~~~math
                  C x_N\exp\left(-c_6\sum_{j=j_0}^N x_j\right)
~~~

by (10). The sum of these bounds is finite by integrating $\exp(-c_6 t)$ over the consecutive intervals of lengths $x_N$. This proves (1).

By monotonicity of $P_N$, summing over $N\le l\le2N$ now gives $P_N^{1/3}\ln N/N\to0$. Another consequence is that for every fixed $`M>0`$ the indices with $P_N\ge M(N/(\ln N)^2)^3$ satisfy

~~~math
                     \sum_{\text{such }N}\frac1{N\ln N}\lt \infty .
~~~

### A product over every index

The same series converges for the following product over **every** sufficiently late index, without waiting for the degree to double,

~~~math
      \boxed{\displaystyle Q_N=\prod_{j_0\le j\le N}
                       \left(1+\frac{2r_j}{3n_j+2r_j}\right),
                 \qquad\sum_{N\ge3}\frac{\ln N}{N^2}Q_N^{1/3}
                          \lt \infty .}                                  \tag{10a}
~~~

In particular $Q_N=o((N/\ln N)^3)$. As for (1), a positive limit of $f_j$ yields a bounded product. Otherwise at **each** index set $A=Y/(nM_j)$ and $v=r_j/n$. The proof of (9) and the following collision argument used only the current word. Thus when $`A<3/4`$,

~~~math
                 v\le(3/2-c_3q_j+O(\epsilon_j))A .
~~~

For $B'=2v/(3+2v)$ this implies

~~~math
       B'\le (1-c_8 q_j)\frac{A}{1+A}+O(\epsilon_j u_j).
~~~

Indeed $v/(3/2)\mapsto B'$ is $s\mapsto s/(1+s)$, whose derivative stays bounded below on $[0,1]$, and $A\ll u_j$ in this case. When $A\ge3/4$ the same conclusion holds by $`B'\le2/5<3/7\le A/(1+A)`$ and $q_j\ll1$.

Concatenating two copies of the current word gives

~~~math
     f_{j+1}\le M_j+(1+2/j)Y/n,\qquad
     R'=\frac{f_j}{f_{j+1}}-1
              \ge \frac{A}{1+(1+2/j)A}.
~~~

Hence $`B'\le(1-c_8 q_j)R'+O(\epsilon_j u_j)`$ after choosing $c_8$ small enough. Taking logarithms gives (8) for $B'$ with $`\Delta_j=\ln(f_j/f_{j+1})`$. Use $`\sigma_j=\ln(1/f_{j+1})`$ in (10). Here $f_{j+1}\ge f_j/2$ since the unnormalized minimum over units cannot decrease when the width and price increase. Thus $`\sigma_j\le\tau_j+\ln 2`$, enough for the same derivative estimate. This proves (10a).

In terms of the partial sum $`V_N=\sum_{j_0\le j\le N}r_j/n_j`$, one consequence is

~~~math
         \sum_{N\ge3}\frac{\ln N}{N^2}
                          \exp\left(\frac{\ln(7/5)}3 V_N\right)
                                          \lt \infty .
~~~

Indeed the function $\ln((3+4v)/(3+2v))$ is concave on $[0,1]$, so it is at least $v\ln(7/5)$. Both series (1) and (10a) still allow unbounded products. Either product would be bounded if and only if uniform exponential growth holds, by the first ratio theorem and $\omega_j\ge1/2$ on $K$.

## A strict advance in the critical window

We now return to **all** indices under $f_j\to0$, using $\tau_j$ from the data at each index. Write

~~~math
    m=\lceil Y/H\rceil,\qquad
    g=\min\{\ln M(\beta):\ \beta\text{ a nontorsion unit of degree }
                                          \le\lceil Y\rceil\}.
~~~

For a monic integer polynomial $B$ of positive degree $e$ with unit constant term, let $E_B(w)$ be the log Euclidean covolume of its first $w$ coefficient shifts minus $w\ln M(B)$. With roots counted with multiplicity, set

~~~math
       U_B(w)=\frac12\sum_{B(z)=0}
                    \ln^+\!\left(\frac{\min(w,1/|\ln|z||)}e\right),
                \qquad T=E_P(m)+U_P(m),
~~~

using $1/0=\infty$, $\ln^+(t)=\max(0,\ln t)$ and $P$ the minimal polynomial of $\alpha$. Then

~~~math
       \boxed{\displaystyle
         d=o(T),\qquad c_7 q_j Y\le T\le Y/2+O(d\ln j) .}            \tag{11}
~~~

Uniformly for $m/2\le b\le2m$ put

~~~math
        R_b=(T-bg)_+,\qquad W_b=(bH+T-Y)_+,\qquad
                        C_b=D_b(x)\cap nD_b(x).
~~~

The following estimates keep the entire excess $T$ even when it is $o(Y)$,

~~~math
 \boxed{\begin{aligned}
        bH+T-R_b-o(T)&\le L_b\le bH+T+o(T),
             \\ W_b-2R_b-o(T)&\le\ln |C_b|\le W_b+o(T).
 \end{aligned}}                                                       \tag{12}
~~~

In particular when $g\ge H/2$, for every fixed $`0\le\eta<1/2`$ the width

~~~math
                  b=\left\lceil\frac{Y-\eta T}{H}\right\rceil
~~~

satisfies

~~~math
  \boxed{\displaystyle
        (1-2\eta-o(1))T\le\ln|C_b|\le(1-\eta+o(1))T .}              \tag{13}
~~~

Indeed $(T-Y/2)_+=o(T)$ by (11), applying its upper bound only if $T\ge Y/2$. Then $R_b\le(\eta/2+o(1))T$, giving (13). In particular at $m$ the answer is $(1+o(1))T$. At a fixed positive $\eta$ we obtain exponentially many nonzero values strictly before $Y/H$, with signed digits on **both** sides. For this statement widths are unrestricted by the cap $n$.

There are $O((\ln J)^2)$ indices through $J$ where $`g<H/2`$. Indeed let $`\ell_j=\lceil8\log_2 j\rceil`$. Use a unit attaining $g$ as trial at $j+\ell_j$. By the same [later score comparison and summation (3), (10)](the-ratio-count-at-a-decrease-of-the-selection-score.md#proof) we have

~~~math
   g\ge f_{j+\ell_j}-\frac{3t_{j+\ell_j}\lceil Y\rceil}{2n_{j+\ell_j}},
    \qquad
   \frac{g}H\ge \frac g{f_j}\ge\frac{f_{j+\ell_j}}{f_j}-O(j^{-7}).
~~~

Here the relative error is $`O(2^{-\ell_j}u_j\ln n)`$. Each log decrease between successive scores occurs at most $O(\ln J)$ times in $`\sum_{j\le J}\ln(f_j/f_{j+\ell_j})`$, and the total decrease through $2J$ is $O(\ln J)$ by (2). This proves the assertion. The relaxed denominator estimate (5) and the product bound (1) do not discard any of these indices.

### Proof at the scale of the actual excess

The [onset argument](the-determinant-at-the-onset-of-many-signed-ratios.md#the-two-volume-bounds) bounds $E_P(m)$ between zero and $(d/2)\ln(m+d)+(d-1)H$. Thus the upper bound in (11) follows by $U_P(m)\le(d/2)\ln(m/d)$ and $m\ll d j^4$. For $w\ge d$ let $\mathcal Z_w$ be the centered zonotope of the first $w$ powers with coefficients in $[-1/2,1/2]$, measured in the integral basis of $O$. By [the ordinary projected volume estimate (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width),

~~~math
 \begin{aligned}
  \ln\mathop{\rm vol}\mathcal Z_w
       &=(w-d)H+E_P(w-d)+U_P(w)
       \\ &\quad +O\!\left(d\left(1+H+\ln(1+E_P(w-d)/d)\right)\right).
 \end{aligned}                                                       \tag{14}
~~~

Indeed passage from the orthogonal projection of the cube to the power basis has log Jacobian $(w-d)H+E_P(w-d)$ by complementary minors. The first $d$ columns supply a unit cell, so $L_m\le\ln\mathop{\rm vol}\mathcal Z_m+d\ln2$ by thickening. Since $E_P$ is nondecreasing by Jensen on the orthogonalized shifts, (4) and (14) yield

~~~math
           c_1 q_jY\le L_m-mH\ll T+d .
~~~

But $`q_jY/d=(\ln2)H^{-1/3}\tau_j\to\infty`$, proving (11). For widths $w\asymp m$, the [angular comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
       |E_P(w)-E_P(m)|\ll d+(T+d)/\ln(m/d)=o(T).
~~~

The change in $U_P$ is $O(d)$. Thus the error in (14) is $o(T)$ since $d\ln(1+T/d)=o(T)$, and

~~~math
           \ln\mathop{\rm vol}\mathcal Z_w=wH+T+o(T).
~~~

This proves the upper bound on $L_b$. The same estimate at $w=b+d$ will be used below.

### The support lower bound

Apply the [full gcd and projected volume formulas (3)–(4)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at width $b$. They apply since $L_b/b\le H+O(Y/b)=o(1)$. Let $\Lambda$ be the integral lattice of width-$`b`$ relations at $\alpha$, and take the greatest-rank minimizer in

~~~math
       B_u=\min_{M\subseteq\Lambda}
                      ((b-\mathop{\rm rank} M)u+\ln\det M),
                 \qquad u=\ln\sqrt2 .
~~~

Let $D$ be its codimension and $F$ its monic polynomial gcd. Write $f=\deg F$, $h_F=\ln M(F)$ and $`X=L_b-bh_F`$. Then $F$ has unit constant term, $P\mid F$ and

~~~math
      0\lt X\le T+o(T),\quad
      f\le D\ll X/\ln(b/L_b)=o(T),\quad E_F(b)=O(T).
~~~

If $F/P$ has a nontorsion factor, its log measure is at least $g$ since $f=o(T)$ and $T=O(Y)$, even if the factor is another copy of $P$. Then $L_b\ge bH+bg$ suffices. Otherwise write $F=PC$ for a product $C$ of cyclotomic polynomials, allowing multiplicities or $C=1$. We claim

~~~math
                      E_F(b)\ge E_P(b)-o(T).                          \tag{15}
~~~

Here are the checks for applying [the proof for a cyclotomic part](the-determinant-at-the-onset-of-many-signed-ratios.md#the-cyclotomic-part-cannot-cancel-the-leading-term) with error scale $T$. First $\deg C=o(T)$ and $E_C(b)=O(T)$ by [the signed combination estimate (6)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations) on $F/P$. The degrees are $o(T)$ and $b/T\to\infty$, so the logarithmic energy approximation and splitting of the cyclotomic factors there have errors $o(T)$ for each fixed list of primes. In particular a degree $a=o(T)$ and excess $O(T)$ cost $O(a+(T+a)/\ln(b/a))=o(T)$ at any fixed change of width.

The one further requirement is a bound on the excess for $P_r$, the polynomial of the $`r`$th powers of the roots of $P$, with limiting constant independent of the fixed odd prime $r$. Use the [interleaving inequality (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $2b$ and exponent $r$. Since all powers preserve degree, the first powered polynomial is $P_r$ of degree $d$, with log measure $rH$. Hence

~~~math
         E_{P_r}(b)\le E_P(2rb)+d rH
                         \le E_P(b)+o_r(T)\le T+o_r(T).
~~~

The $P_r$ are irreducible and pairwise coprime by their different measures. Thus in the cited proof a negative cross term below $-\epsilon T$ between $P$ and $C$ would give one below $-\epsilon T/2$ between $P_r$ and $C$ at each of arbitrarily many sufficiently large fixed primes. The splitting error in that implication is $O(T/\sqrt r)+o_r(T)$ by the uniform limiting bound just proved. The sum of the energy vectors for $l$ such powered polynomials has squared norm at most $(2l+o_l(1))T$ by coprimality, whereas the squared norm for $C$ is $O(T)$. Cauchy–Schwarz excludes this for large fixed $l$, proving (15).

### Keeping the radial contribution after quotienting

Let $Z$ be the cube $[-1/2,1/2]^b$ projected orthogonally off the fitting shifts of $F$, and $J$ the same projection of $\Lambda$. The log covolume of the fitting shifts is $`D_b^F=(b-f)H+E_F(b-f)`$. The projected volume formula gives

~~~math
                 L_b=D_b^F+\ln\mathop{\rm vol}(Z\bmod J)+o(X).
~~~

Here $`E_F(b-f)=E_F(b)+o(T)`$ by angular comparison. The rank of $J$ is $k=f-d$. Every sublattice $J'\subseteq J$ of rank $l$ satisfies

~~~math
             \ln\det J'\ge B_u-(f-l)u-D_b^F\ge -O(D).
~~~

Indeed lift a basis and adjoin the fitting shifts to get a trial for $B_u$. The last inequality uses [the determinant comparison (14)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial) giving $D_b^F\le B_u+uD$.

If $`k>0`$, subtract one point of any nonempty fiber in $Z$ to place its differences in $J$ at radius $\sqrt b$. Scale $J$ by $\sqrt{k/b}$ in its span. By [the ball count (2)](linear-equations-on-several-binary-words.md#counting-in-balls) at radius $\sqrt k$, the log multiplicity is at most

~~~math
                  (k/2)\ln(b/k)+O(D).
~~~

This follows since each negative log subdeterminant after scaling is bounded by that expression. For $k=0$ take the log multiplicity and the first term to be zero. By the lower half of the projected volume estimate (23) cited above,

~~~math
 \begin{aligned}
       \ln\mathop{\rm vol} Z
         &\ge U_F(b)-O(f)
         \\ &\ge U_P(b)+(k/2)\ln(b/k)-O(f).
 \end{aligned}
~~~

Indeed changing the denominator on $P$ from $d$ to $f$ costs at most $(d/2)\ln(f/d)$, and the cyclotomic roots contribute $(k/2)\ln(b/f)$ exactly. The two losses sum to at most $(f/2)\ln2$. Thus the quotient volume retains at least $U_P(b)-o(T)$ in its logarithm. Combining with (15) proves $L_b\ge bH+T-o(T)$ in this case and finishes the support bound.

### Passing to signed values

All binary and signed readings and the equalities between signed readings and $n$ times signed readings transfer exactly to $x$. A nonzero difference being tested has log absolute norm at most $`d\ln(4bn)+bH=O(Y)<\ln p`$. Thus work in the order. For the lower bound, by thickening as for (6),

~~~math
       \ln |A_b(\alpha)+n A_b(\alpha)|
                         \le d\ln(n+2)+bH+T+o(T).
~~~

Subtracting one pair in a largest fiber of the sum gives distinct elements of the intersection. Its log size is at least $2L_b-Y-bH-T-o(T)$ and also nonnegative, as required.

For the other direction each intersection value is $nz$ for $z\in O$ such that $nz$ is a signed reading. Use the [Lewis metrics](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) on widths $b,\ldots,b+d$. The norm of $z$ at width $b$ is at most $\sqrt d/n$, and the identity and multiplication by $\alpha$ contract at each step. The final negative log covolume of $O$ is at most $\ln\mathop{\rm vol}\mathcal Z_{b+d}=bH+T+o(T)$ by [the zonotope determinant bound (5)](all-ideals-at-a-single-slow-binary-word.md#volume-after-identifying-native-readings). Applying [the varying norm rank estimate (3)](a-determinant-price-for-signed-representations-at-every-start.md#a-rank-estimate-for-varying-norms) at this radius gives $\ln |C_b|\le(bH+T-d\ln n)_++o(T)$, completing (12).
