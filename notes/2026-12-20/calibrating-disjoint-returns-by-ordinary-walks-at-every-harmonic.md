# Calibrating disjoint returns by ordinary walks at every harmonic

## Two finite experiments

Let $p$ be an $n$-bit prime, let $x$ have order at least $n$, and put $m=\lfloor n/2\rfloor$. An ordinary step is $x^I-x^J$ modulo $p$, with independent uniform indices in $[0,m)$. Write $M_j$ for its return probability after $j$ independent steps and set

~~~math
 \begin{aligned}
 q&=\min\{j\ge1:(2j)^{2j}M_j\ge(2j)!\},\qquad
 \sqrt{mq}\le h\le\sigma_0m,\qquad s=h/m,\qquad T=h^2/m,
 \\ \Delta_j&=1-M_{j+1}/M_j,\qquad a=\lfloor15h/16\rfloor .
 \end{aligned}
~~~

Here $\sigma_0>0$ is a sufficiently small absolute constant. We work at sufficiently large inputs with $q\le\delta_0m$, where $0<\delta_0<\sigma_0^2$. Choose any one integer $h$ in the indicated range. In particular $2h<m$. For a fixed parameter $\eta$, all correction probabilities below depend only on $m,h$.

* For $N$, take $h$ ordinary steps **conditioned on the two lists of indices being disjoint**. Repetitions within a list are allowed. Add the extra steps specified below, then ask for the probability of return to zero.
* For $R(\eta)$, take $h$ ordinary steps without conditioning, add a different set of extra steps, then ask for the probability of return to zero.

Put $F(X,W)=e^X+e^W-1$. Compute the rational numbers

~~~math
 b_k=m\sum_{\substack{0\le i,j\le h\\ i-j=k}}
 [X^i W^j]\ln F\ \frac{[X^{h-i}W^{h-j}]F^m}{[X^h W^h]F^m}
       -h\,{\bf1}_{k=1},\qquad 1\le k\le h .                         \tag{1}
~~~

For each $k$ there are $m$ independent trials. In each trial add $k$ times a fresh ordinary step with the indicated probability, otherwise add zero. All trials are independent of the initial lists.

~~~math
 \begin{array}{c|c}
    \text{experiment}&\text{probability of adding the step}\\ \hline
    N &(-b_k)_+/m
    \\ R(\eta)&(b_k)_+/m+{\bf1}_{k=1}\eta s^2
 \end{array}
~~~

Here $u_+=\max(u,0)$. Only $0\le\eta\le1$ will be used. We prove $b_1=T(1+O(s))$ and $\sum_{k\ge2}k^4|b_k|\ll Ts$, so these are valid probabilities. Thus the main change from the disjoint experiment to the ordinary one is about $T$ extra ordinary steps. The smaller corrections remove the entire term linear in the departure of the phases from alignment.

**All-prime comparison.** There are absolute $c,C>0$ such that

~~~math
 \boxed{\displaystyle
 R\big(C(\Delta_a+1/h)\big)\lt N<
 R\big((1+s/4)\Delta_{h+\lceil128T\rceil}\big).}                                     \tag{2}
~~~

In particular $N<R(c/h)$ at every such prime, since $\Delta_{h+\lceil128T\rceil}\gg1/h$. The two deficits in (2) each use just two consecutive counts. The return probability $R$ decreases with $\eta$.

**A sufficient improvement.** Fix any rule selecting $h$ in this range. Uniform exponential growth of ordinary subset sums is equivalent to the existence of $\delta>0$ such that at every sufficiently large eligible input with $q\le\delta m$,

~~~math
                 \boxed{\displaystyle N\le R(2^{-\lceil h/q\rceil}).} \tag{3}
~~~

This is a single comparison of rational numbers. In the direction of (3), the proved bound uses $(1+s/4)\Delta_{h+\lceil128T\rceil}$ in place of $2^{-\lceil h/q\rceil}$. A lower bound $\Delta_{h+\lceil128T\rceil}\ge 2^{-\lceil h/q\rceil}$ would suffice. For $h=\lceil\sqrt{mq}\rceil$ the required increase in probability per trial is exponentially small in $\sqrt{m/q}$ relative to $s^2$. Taking $h=\lfloor\sigma m\rfloor$ with any fixed $0<\sigma<\sigma_0$ makes the relative increase exponentially small in $m/q$. In this case choose $\delta_0<\sigma^2$. Establishing (3) remains open.

## The character calculation

For a uniform frequency $u$ modulo $p$ put $z_i=\exp(2\pi\mathrm i ux^i/p)$, $0\le i<m$. Rotate all the $z_i$ by the same angle until their average is real and nonnegative. This preserves every balanced product. Put

~~~math
   V_k=m^{-1}\sum_i z_i^k,\quad v=V_1,\quad
   Y_k=|V_k|^2,\quad Y=Y_1,\quad d=1-Y .
~~~

Thus $M_j=\mathbb E Y^j$. The characteristic function of the initial disjoint experiment is the real number

~~~math
     D=\frac{[X^h W^h]\prod_i F(Xz_i,W\bar z_i)}
                 {[X^h W^h] F(X,W)^m}.
~~~

Indeed the one-site factor allows slots of only one sign. Factorial denominators give the ordered-list counts after multiplication by $(h!)^2$.

Write $G_\eta$ for the characteristic function in $R(\eta)$ and $L$ for that in $N$. With $G=G_0$ we have

~~~math
 \begin{aligned}
   G_\eta&=Y^h\prod_{k=1}^h
     \left(1-\left((b_k)_+/m+{\bf1}_{k=1}\eta s^2\right)(1-Y_k)\right)^m,
   \\ L&=D\prod_{k=1}^h\left(1-(-b_k)_+(1-Y_k)/m\right)^m .
 \end{aligned}
~~~

The probabilities are the uniform averages of these functions. We will prove the following pointwise comparison. For $v\ge1/2$, $L>0$ and

~~~math
 \boxed{\displaystyle
        \ln(L/G)=-T\,\frac{d^2}{Y}+O(Ts\,d^2).}                      \tag{4}
~~~

For $v<1/2$ we have $|L|+G\le e^{-h/2}$ for all sufficiently large inputs. The square on $d$ in (4) is important even when $d$ is far smaller than any power of $s$.

### Keeping the two lists balanced

Here are details of the convergent expansion used for (4). Write $c_{ij}=i!j![X^i W^j]\ln F$. For $l=i+j\ge2$,

~~~math
                       |c_{ij}|\le C_1^l l!.
~~~

This follows from Cauchy's inequality on a small fixed bidisk on which $|F-1|<1/2$. Pure coefficients vanish for $l\ge2$. For a set $S$ among $h$ positive and $h$ negative labelled slots, with $i$ positive, $j$ negative and $l=i+j\ge2$, assign the weight

~~~math
      w(S)=c_{ij}m^{1-l} V_{i-j}/v^l,\qquad V_{-k}=\overline{V_k}.
~~~

For a set of available slots $A$ let $Z_A$ sum products of these weights over families of pairwise disjoint subsets of $A$, including the empty family. Write $Z$ for all $2h$ slots and $Z^0$ for the same sum with all phases one. Expanding the exponential of the sum of the logarithms of the one-site factors gives

~~~math
                    D=Y^h Z/Z^0.                                    \tag{5}
~~~

In detail, each block of a partition of the slots contributes $m c_{ij} V_{i-j}$. Divide by $mv$ for each slot. Singletons now have weight one, leaving the family formula. This calculation works as a polynomial identity in the formal moments with $V_0=1$, $V_1=V_{-1}=v$.

We record two bounds on $\ln Z$. The first gives a uniform analytic remainder. Allow the moments and $v$ to be complex, with $|v|\ge1/4$, $|V_{\pm k}|\le C_2(1+k)^4$ for a fixed absolute $C_2$. For small enough $s$,

~~~math
          \ln Z=-T/v^2+E,\qquad |E|\le C_3 Ts .                       \tag{6}
~~~

To see this, for every slot $i_0$,

~~~math
 \sum_{\substack{S\ni i_0\\ |S|\ge r}}2^{|S|}|w(S)|
       \le\sum_{l\ge r}\binom{2h-1}{l-1}
                   C_4^l l!\,m^{1-l}
       \ll s^{r-1}\qquad(r=2,3).
~~~

Apply the recursion

~~~math
          Z_A=Z_{A\setminus\{i_0\}}+
               \sum_{i_0\in S\subseteq A,\ |S|\ge2}w(S)Z_{A\setminus S}.
~~~

Induction on $|A|$ gives $`|Z_A/Z_{A\setminus\{i_0\}}-1|\le C_5s<1/2`$. Indeed delete the other $|S|-1$ slots successively in the smaller set, with each inverse ratio bounded by two. All denominators are nonzero. Define the logarithm by summing the small logarithms of successive ratios in a fixed deletion order. Each log ratio is the sum of the incident two-slot weights in the current set up to $O(s^2)$, since the one further inverse ratio is $1+O(s)$ and larger sets have total weight $O(s^2)$. Each pair is counted once. The only nonzero pairs are opposite signs, with $c_{11}=-1$, giving (6). For actual phases the full $Z$ is real by exchanging the lists and is positive by continuity from zero weights, scaling all nonsingleton weights by a common real number from zero to one.

### The exact linear term

At the all-one moments the derivative of $\ln Z$ along the segment to the given moments is

~~~math
                     2\sum_{k=1}^h b_k(\Re V_k-1).                  \tag{7}
~~~

Indeed in the coefficient numerator of $D$ the exponential has exponent $m\sum_{i,j}c_{ij}V_{i-j}X^i W^j/(i!j!)$. Differentiate this exponent and subtract the derivative of $2h\ln v$ in (5). The conjugate indices have equal real coefficients. This gives exactly (1).

The contribution of $-T/v^2$ to (7) is $2T(v-1)$. By (6) and Cauchy's derivative bound, taking real directions of size $k^4$ with either sign for the two moments at $\pm k$ simultaneously, we obtain

~~~math
               \sum_{k=1}^h k^4|b_k-T{\bf1}_{k=1}|\ll Ts .          \tag{8}
~~~

Indeed take all signs at once to give the absolute values and use a fixed small disk for the complex segment parameter, keeping $|v|\ge1/4$. This proves the claimed bounds on the trial probabilities.

For the actual phases $|1-V_k|\le k^2(1-v)\le k^2 d$ for $k\ge1$. To verify this average $|z^k-1-k(z-1)|\le\binom{k}{2}|z-1|^2$ on the unit circle. Thus on the segment of moments from all ones to the actual ones, every point admits a complex disk of radius $c_6/d$ in the segment parameter within the domain of (6). This uses $v\ge1/2$, with the case $d=0$ immediate. The Taylor error of $E$ after its linear term is $O(Ts d^2)$ by the second derivative bound along this segment. Therefore

~~~math
        \ln(D/Y^h)=-T(1/Y-1)
             +2\sum_k(b_k-T{\bf1}_{k=1})(\Re V_k-1)
             +O(Ts d^2).
~~~

Use $2(\Re V_k-1)=-(1-Y_k)-|1-V_k|^2$ and (8). The extra steps in $L/G$ add $\sum_k b_k(1-Y_k)$ to the logarithm with error $O(Ts^2 d^2)$, since $1-Y_k\le k^2d$ by averaging $|z_i^k-z_j^k|^2\le k^2|z_i-z_j|^2$. The remaining terms are $-T(1/Y-1)+Td=-Td^2/Y$. This proves (4).

We keep the contributions of triples of slots. The resulting bound is

~~~math
 \begin{aligned}
  \ln(L/G)&=-Td^2\left(\frac1Y+s\,\frac{2-d}{Y^2}+O(s^2)\right)
                                      &&(v\ge1/2),
  \\ \ln(G/Y^h)&=-(1+s+O(s^2))Td        &&(Y>0).
 \end{aligned}                                                        \tag{4a}
~~~

To check the next term in (6), insert a factor $u^{l-1}$ into each weight of size $l$. For $|u|\le c_0/s$ the same recursion and log bound give $|\ln Z|\ll h$ uniformly on the previous complex domain, with $c_0$ small. Thus terms of degree at least three at $u=1$ contribute $O(hs^3)=O(Ts^2)$ by Cauchy's bound. A triple with both signs has $c_{21}=c_{12}=1$, hence weight $1/(m^2v^2)$. In the logarithm we subtract products of two intersecting pairs and half the square for a repeated pair. There are $h^2(h-1)$ triples, the same number of unordered pairs of distinct intersecting opposite-sign pairs, and $h^2$ repeated pairs. This gives

~~~math
 \begin{aligned}
   [u^2]\ln Z
     &=\frac{h^2(h-1)}{m^2}\left(\frac1{v^2}-\frac1{v^4}\right)
                           -\frac{h^2}{2m^2v^4},
   \\ \ln Z&=-T/v^2-Ts(1-v^2)/v^4+O(Ts^2)\qquad(u=1).
 \end{aligned}
~~~

Here $1/m\le s^2$. The triple weight differs from the product of the two pair weights. This distinction determines the sign of the correction.

Apply the same first and second derivative bounds as in (7)–(8) to this new analytic remainder. We get $\sum k^4|b_k-T(1+s){\bf1}_{k=1}|\ll Ts^2$, proving the second line in (4a) by expanding the trial factors. The new term in $\ln(L/G)$ is $`-Ts\,d/Y^2+Ts\,d=-Ts\,d^2(2-d)/Y^2`$, and both the Taylor remainder and the log trial errors are $O(Ts^2 d^2)$. This proves the first line.

For $v<1/2$ use coefficient circles $|X|=|W|=s$. The numerator in $D$ is at most $s^{-2h}\exp(2hv+O(ms^2))$ in absolute value by the linear terms of $\ln F$. Its denominator is at least

~~~math
        \frac{m^{2h}}{(h!)^2}(1-h/m)^h
                  \ge s^{-2h}\exp(2h-O(T+\ln h)).
~~~

Indeed the second list can avoid all indices in the first. This proves the remaining bound since $G\le Y^h$.

## Passing from the phases to two consecutive-count bounds

### The weight of large Fourier averages

Write $S$ for the log number of ordinary binary sums on the $m$ positions. By [the dimension comparison (7)](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#weighted-estimates-and-the-size-of-a-dissociated-subset), a largest subset with all binary sums distinct has size $O(q)$. Hence $S\ll q\ln(em/q)$ by the [binary Sauer bound](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#a-lower-bound-on-the-increase-of-the-normalized-moments). Require each of two lists of length $2h$ to have distinct entries within that list and apply Cauchy–Schwarz to their sums. This gives

~~~math
       M_{2h}\ge e^{-S}\left(\frac{(m)_{2h}}{m^{2h}}\right)^2
                     \ge \exp(-C_7 h s\ln(e/s)),                     \tag{9}
~~~

with a falling factorial. Indeed $q\le T$ and $u\ln(em/u)$ is increasing up to $m$. By log convexity of $M_j$, the deficits $\Delta_j$ are nonincreasing and $\Delta_a\ll s\ln(e/s)$ by (9).

Take the measure $\nu$ with density $G/\mathbb E G$ over the uniform frequencies. By (8) and $1-Y_k\le k^2 d$,

~~~math
              Y^{\lceil3h/2\rceil}\le Y^h e^{-C_8 T d}\le G\le Y^h .
~~~

In particular $\mathbb E G\ge M_{2h}$. Also for $G>0$,

~~~math
             e^{-2\eta T d}\le G_\eta/G\le e^{-\eta T d}
                        \qquad(0\le\eta\le1).                       \tag{10}
~~~

This follows directly from the first trial factor, whose base is $1-O(s^2)$ uniformly. In averages divided by $\mathbb E G$ the range $v<1/2$ can be dropped with absolute error $O(e^{-h/3})$ for both $L$ and $G_\eta$, by (9) and the small-$`v`$ bound. In the remaining range (4) gives

~~~math
                       e^{-5Td^2}\le L/G\le e^{-Td^2/2}.             \tag{11}
~~~

Here and below $s$ is sufficiently small by the choice of $\sigma_0$.

We need a little mass away from perfect alignment. For an absolute $c_9>0$,

~~~math
                    \nu(d\ge 1/h)\ge c_9 .                          \tag{12}
~~~

Indeed $\sqrt d$ is subadditive as a function of the frequency. It is the Euclidean norm of $`(z_i\bar z_j-1)_{i,j}`$ divided by $\sqrt{2}m$, and the ratios multiply under addition. If $`\{d<1/h\}`$ consists only of zero its $\nu$-mass is at most $1/(p M_{2h})=o(1)$ by (9). Otherwise take a nonzero element of this set. Its multiples run through the prime cycle, and $\mathbb E Y=1/m$ by distinctness. The first multiple at distance at least $2/\sqrt h$ has distance at most $3/\sqrt h$. Translate the whole set by that multiple into $1/h\le d\le16/h$. There $G$ is bounded below by an absolute positive constant by the preceding lower bound. Since $G\le1$ the translated mass is at least a constant times the original mass. This proves (12).

### The proved increase in ordinary steps

Let $k=h+\lceil128T\rceil$ and $b=\Delta_k$. We have $k\le2h$ for small $s$, and $b\gg1/h$ by the same proof as (12) under the density $Y^k/M_k$. Indeed $Y^k$ is still bounded below by an absolute positive constant on the translated set. Put

~~~math
 \eta=(1+s/4)b,\quad \lambda=(s+b)/16,\quad
 \rho=(1-2\lambda)b,\qquad \tau=(1-\lambda)b .
~~~

We prove $N<R(\eta)$. This time take expectations with density $Y^k/M_k$, under which $d$ has mean $b$. On $v\ge1/2$ set $W=G/Y^k$ and $A=(1-\rho)^{-(k-h)}e^{-T\rho}$. By (4a),

~~~math
 -(1+2s)Td\le\ln W+(k-h)\ln(1-d)\le-Td .
~~~

In particular $W\le A$ for $d\le\rho$, by monotonicity of the upper bound on $\ln W$. By the first trial factor and (4a),

~~~math
 \begin{aligned}
  0\le-\ln(G_\eta/G)&\le(1+O(s^2))\eta Td\le (1+s/2)b Td,
  \\ \ln(G_\eta/L)&\ge Td\big((1+3s/2+d)d-(1+s/2)b\big)
                        \ge B Td(d-\rho),\qquad B=1+3s/2+2\rho.
 \end{aligned}
~~~

For the last inequality use the tangent at $\rho$ to the quadratic in parentheses. Its value there is nonnegative since $(1+3s/2+\rho)\rho/b=1+(11s+7b)/8+O((s+b)^2)$.

We claim on this range that

~~~math
                  (G_\eta-L)/Y^k\ge A B Td(d-\tau).
~~~

Below $\rho$ the only case to check has $L>G_\eta$. Use $L\le G$, $1-e^{-x}\le x$ for $x\ge0$ and $W\le A$. From $\rho$ through $\tau$ the signs suffice. For $d\ge\tau$ use $1-e^{-x}\ge xe^{-x}$ at $x=B Td(d-\tau)$. The required bound follows if $W e^{-2bTd-BTd(d-\tau)}\ge A$. Indeed

~~~math
        \ln(W/A)\ge127T(d-\rho)-2sTd,
~~~

and $d-\rho\ge\lambda d$, $B\le2$. This proves the claim.

The full average of $d(d-\tau)$ under $Y^k/M_k$ is at least $b(b-\tau)=\lambda b^2$. The range $v<1/2$ costs $O(e^{-h/3})$ for the actual comparison by (9) and exponentially little for this bounded quadratic. Since $A\ge1$, $b\gg1/h$ and $s\ge1/h$, the average is strictly positive after accounting for both errors. This proves the right inequality of (2).

### The reverse comparison

Put $r=K(\Delta_a+1/h)$ for a sufficiently large absolute $K$, decreasing $\sigma_0$ so that $r$ is small. For $u\ge r$,

~~~math
 \begin{aligned}
      \nu(d\ge u)&\le e^{-(h-a)u}
                   \frac{M_a}{M_{\lceil3h/2\rceil}}
                       \le e^{-hu/32},
      \\ \mathbb E_\nu[d^2{\bf1}_{d>r}]&\ll r^2 e^{-hr/32}.
 \end{aligned}                                                       \tag{13}
~~~

Indeed $\ln(M_a/M_{\lceil3h/2\rceil})\le 2h\Delta_a$ by monotonicity and smallness of the deficits. The second bound follows by integrating the first, since $hr\ge K$.

Take $\eta=10r\le1$. On $d\le r$ we have $(L-G_\eta)/G\ge0$ by (10) and (11). On $1/h\le d\le r$ it is at least a constant times $e^{-5Tr^2}Tr/h$, using $Tr/h=sr\le1$. By (12) and (13) this range has $\nu$-mass at least $c_9/2$. On $d>r$ with $v\ge1/2$ the total loss is at most $5T\mathbb E_\nu[d^2{\bf1}_{d>r}]$. Its ratio to the gain is

~~~math
                         O\left(hr\,e^{-hr/32+5Tr^2}\right),
~~~

which is small by first choosing $K$ large and then $s$ small. The exponentially small discarded error is again negligible. This proves $N>R(10r)$ and finishes (2).

## Why the exponentially small improvement suffices

If ordinary subset sums grow uniformly exponentially, $q\gg m$ by the [factorial criterion](the-second-order-cost-of-disjoint-lists-at-one-integer.md#a-test-using-integer-counts). Thus (3) holds for some $\delta$.

Suppose growth fails. Choose $j_0=\lfloor\ln n\rfloor$ in the [short prefix criterion (2)](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#a-fixed-weight-and-an-exact-limit). There are inputs with the increment at that prefix tending to zero. The [fixed weight estimate](the-fixed-weight-phase-cost-with-an-exponential-error-in-the-reciprocal.md#a-consequence-at-the-same-prime-and-multiplier) gives a nontorsion algebraic unit $\alpha$ reducing to the multiplier at that prime, of degree $D_0\le j_0$ and log measure $H\to0$ with $H\gg(\ln\ln j_0/\ln j_0)^3$. By the [factorial crossing calculation](the-least-overlap-and-the-upper-tail-for-two-lists-with-equal-sums.md#finding-the-minimizing-length), $q/m\sim H/2$. In particular $h/q\sim 2s/H$, with $h/q\to\infty$ and $h/q=o(\ln m)$ by the choice of prefix and the full range of $h$. The counts for $M_j$ through $2h$ agree with the counts at the unit by the norm bound $D_0\ln(4h)+mH=o(n)$ for the log absolute norm of a nonzero difference.

The estimate we need is

~~~math
            \Delta_a+1/h=o\left(2^{-\lceil h/q\rceil}\right).         \tag{14}
~~~

It uses a point below $a$ at which the exponential average already has nearly its maximal cost. Take $l=\lfloor7h/8\rfloor$. At the unit average over a Haar character $\chi$ and an independent uniform common angle $\phi$. Write $V=m^{-1}\sum_{i<m}\chi(\alpha^i)$. By $u^{2l}\le e^{-2l(1-u)}$ for $u\in[0,1]$, restricting $\phi$ to within $1/\sqrt l$ of the aligning angle gives

~~~math
       M_l=\mathbb E|V|^{2l}
        \ll \sqrt l\,\mathbb E\exp(-2l(1-\Re(e^{\mathrm i\phi}V))).
~~~

For the phase $2\pi t$ use $`1-\cos(2\pi t)\ge8\|t\|^2`$, with distance to the nearest integer. Apply the [truncated Gaussian estimate (1) and error (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) to the augmented integer columns $(\alpha^i,1)$ in power-basis coordinates. Each new column either increases rank or has Gram charge at least $H$. Indeed the least squared residual coefficient norm with last coefficient one among real relations is $1+v_i^{\mathsf T}G_{i-1}^+v_i$ in the notation there. Every such relation gives a monic real polynomial divisible by the minimal polynomial, so Jensen and Parseval give norm at least $e^H$. The additional condition of vanishing at one only restricts the relations. Consequently, with $c'=16l/m$,

~~~math
 \begin{aligned}
       \ln M_l &\le -m\Phi_{c'}(H)+O(\ln m),
       \\ 0\le H-\Phi_{c'}(H)
           &\ll \sqrt{sH}\exp\left(-\frac{2l}{mH}+O(s)\right).
 \end{aligned}                                                       \tag{15}
~~~

For the second line use $c'/(e^{2H}-1)\to\infty$ in the stated error formula. At the other end norm packing gives $\ln M_{a+1}\ge-mH-O(D_0\ln(4m))$, by counting possible sums and applying Cauchy–Schwarz. Taking a secant of the log convex moment sequence gives

~~~math
 \Delta_a\le \frac{\ln M_l-\ln M_{a+1}}{a+1-l}
       \ll \sqrt{H/s}\exp\left(-(7/8+o(1))h/q\right)
                  +\frac{D_0\ln(4m)}{h}.
~~~

Since $7/8>\ln2$ and $h/q=o(\ln m)$, this proves (14). The left inequality in (2) and monotonicity now yield $N>R(2^{-\lceil h/q\rceil})$ along the sequence, contradicting (3).

The argument separates two directions of the generating function comparison. The linear response (1) gives (4) uniformly, even extremely close to alignment. The secant in (15) uses a bound on the whole exponential average to constrain an individual ratio of coefficients. Neither argument supplies the missing uniform lower bound on that ratio's deficit.
