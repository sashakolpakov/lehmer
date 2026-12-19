# A second prime dilation removes all low angular frequencies

One can delete **every center below a fixed positive power of the degree** in both prime-average criteria for the log measure. In particular, a matrix estimate restricted to bands whose number of distinct sampled frequencies grows at least as a positive power of the degree would already improve the degree bound.

The second prime acts on a cyclotomic test. On low frequencies it reverses the sign of that test. The two signs together give a lower bound for a sum of squares, while integrality controls just the positive parts. This transfers energy above a fixed power of the degree while keeping a cutoff below the degree.

## What is forced on the surviving bands

Use the [notation and hypotheses of the angular prime averages](prime-dilations-in-a-band-of-angular-frequencies.md#the-matrices-and-the-gain-in-the-degree-bound). Thus $\alpha$ is a nontorsion unit of sufficiently large degree $d$ with no torsion quotients between distinct conjugates. Write

~~~math
  H=\ln M(\alpha),\quad J=\ln d,\quad L=\ln J,\quad
  K=2^{\lfloor\log_2 d\rfloor},\qquad
  s_n=\sum_z x_z^n ,
~~~

where $z$ runs through the conjugates, $x_z=z$ for $|z|\le1$ and $x_z=1/\bar z$ otherwise. Take all $b$ primes $p\in\mathcal P$ in $[X,4X]$, with $J^2/L\le X\le J^3$ integral. Put

~~~math
      a_n=\frac{s_n}{\sqrt{dn}},\qquad
      v_i(n)=\frac{s_{in}}{\sqrt{dn}},\qquad
      u_n=\frac1b\sum_{p\in\mathcal P}v_p(n)
                            \qquad(1\le n\lt K).
~~~

Call a center clean if none of these $b$ primes divides it. For an absolute $\delta>0$ specified by the proof, put $Y=2^{\lfloor\delta\log_2 d\rfloor}$.

**Theorem 1.** Whenever $XH\le L/32$,

~~~math
   \boxed{\displaystyle
     \sum_{\substack{Y\le n\lt K\\ n\ {\rm clean}}}|u_n|^2
        +\frac1L\sum_{Y\le n\lt K}|u_n|^2
                                \gg \frac{L^2}{J}.}                     \tag{1}
~~~

If $XH\le cL^3/J$ with a sufficiently small absolute $c$, the first sum alone satisfies the same bound. In this latter case (1) with just the first sum holds also for the average over **any** subset of at least $J^2/L^2$ of these primes, keeping the original definition of clean.

If $H\le C_0(L/J)^3$ with $C_0$ fixed, take any fixed $0\lt\theta\lt1/3$ and put $D_0=\lceil d H^{1/3-\theta}\rceil$. Then the original moments satisfy

~~~math
  \boxed{\displaystyle
       \sum_{\substack{Y\le n\le D_0\\ n\ {\rm clean}}}
                       \frac{|s_n|^2}{dn}\gg_{C_0,\theta} J,}                 \tag{2}
~~~

uniformly in $X$. For example, $\theta=1/6$ gives an upper endpoint of order $d\sqrt{L/J}$ in this regime.

The two lower bounds concern different vectors. In (1) the summands are squares of actual prime means. We have not established a negative correlation on the same high centers in (2).

### The degree bound

Use the [bands and ratios](prime-dilations-in-a-band-of-angular-frequencies.md#the-matrices-and-the-gain-in-the-degree-bound) from the preceding note. Here a band $I$ fixes the part of $n$ supported on $\mathcal P$ and one dyadic interval for the remaining factor. Set

~~~math
    W_I=\sum_{n\in I}\frac1n+
                  \frac1b\sum_{p\in\mathcal P}\sum_{n\in I}|v_p(n)|^2,
      \qquad R_I=\frac{b\sum_{n\in I}|u_n|^2}{W_I}.
~~~

Keep only bands meeting $[Y,K)$. Let $R_0^+$ be the maximum of one and the ratios on surviving clean bands for $X\le J^2$. Let $R_1^+$ be the analogous maximum throughout $X\le J^3$, keeping also the other surviving bands with their ratios divided by $L$. The common lower endpoint for $X$ is $J^2/L$. Then

~~~math
       \boxed{\displaystyle H\gg
          \max\left\{\frac{L^3}{J^3},\,
                   \frac{L^4}{J^3 R_0^+},\,
                   \frac{L^2}{J^2 R_1^+}\right\}.}                    \tag{3}
~~~

In fact $\sum_I W_I\ll J$ by [the two-cutoff estimates (7)–(8)](prime-dilations-in-a-band-of-angular-frequencies.md#angular-tests-at-two-cutoffs) when $XH\le L/32$. Since $b\asymp X/L$, (1) gives $R_1^+\gg X L/J^2$ there. In the more restricted range with just the clean sum and $X\le J^2$ it gives $R_0^+\gg X L/J^2$. Use the already proved [first term of (3)](prime-dilations-in-a-band-of-angular-frequencies.md#turning-localization-into-a-lower-bound-on-the-measure), then use respectively $X=\lfloor c_1 L/H\rfloor$ and $X=\lfloor c_1 L^3/(JH)\rfloor$ with $c_1$ sufficiently small. These choices obey the upper endpoints. Falling below the lower endpoint already gives the desired bound since the ratios are at least one after taking the maxima.

### The energy with the opposite sign

In the regime $H\le C_0(L/J)^3$, take $X=\lfloor c_0 J^2\rfloor$ as in the [pointwise theorem on opposite signs](prime-dilations-in-a-band-of-angular-frequencies.md#opposite-signs-at-many-individual-centers), decreasing $c_0$ if needed for (1). Denote by $R^+(X)$ the maximum of one and $R_I$ on surviving clean bands at this $X$. The set of centers in that pointwise theorem, with all its sign and amplification conclusions, can be chosen with energy

~~~math
      \boxed{\displaystyle
      \sum_{n\in\mathcal N}\frac{|s_n|^2}{dn}
                       \gg_{C_0}\frac{J L}{R^+(X)} .}
~~~

These centers belong to the original regular bands and need not be above $Y$. In particular they have energy $\gg_{C_0} J$ whenever $R^+(X)\ll_{C_0} L$. An unbounded loss of this fraction therefore requires an unbounded gain over $L$ in the squared amplification ratio on the high bands.

Indeed (1) gives $R^+(X)\gg_{C_0} L$. The first inequality of (4) below applied to $u$, with the bounds on $`\|u\|^2`$ and $\sum W_I$ used in the proof of (1), gives

~~~math
    \sum_{\substack{n\lt K\\ n\ {\rm clean}}}|u_n|^2
      \ll \frac{J R^+(X)}{b}+\frac1L(J/b+XH)+d^{-1/4}
      \ll_{C_0} \frac{L R^+(X)}J .
~~~

Regular centers in the pointwise theorem are clean. Its parameter $B$ is thus $O_{C_0}(R^+(X)/L)$. Apply its estimate (2).

## An inequality for every nonnegative average

For the rest of the proof suppose $H\le1$. Define

~~~math
   T=\lceil d^{1/2+\eta}\rceil,\qquad Q=\lfloor d^{\eta/8}\rfloor,
           \qquad 0\lt\eta\le1/4 .
~~~

We use $\eta=1/4$ for (1)–(3). In the lemma below $\delta=\delta(\eta)>0$ may be chosen smaller for smaller $\eta$. Norms below are Euclidean, and a subscript on a vector restricts its coordinates. Split $1\le n\lt T$ into $A$ for clean $n\lt Y$, $B$ for clean $n\ge Y$, and $C$ for all remaining indices.

**Lemma.** If $x$ is any convex combination of $v_i$ for $1\le i\le d^{1/8}$, then

~~~math
      \|x_A\|^2\ll_\eta \|x_B\|^2+\frac1L\|x_C\|^2+d^{-\eta},
      \qquad
      \sum_{n\lt Y}|x_n|^2
                      \ll_\eta \sum_{Y\le n\lt T}|x_n|^2+d^{-\eta}.   \tag{4}
~~~

The second inequality is the first with the list of excluded primes empty. The coefficients of the convex combination can depend on the prime list. In particular one may take $x=a$ or any average of the prime columns.

### A cyclotomic measurement and its operator bound

Let $c_q(n)$ be the Ramanujan sum over primitive $`q`$th roots, with $c_1(n)=1$, and let $\phi(q)$ denote Euler's totient. Use the weights $w_n(T)$ in [the finite Fourier minorant (3)](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#a-finite-fourier-minorant-with-nonnegative-coefficients). They lie in $[0,1]$ and are at least $1/8$ through $T/2$. For $q\le Q^3$ having no prime divisor in $\mathcal P$ define

~~~math
     (Ux)_q=\sum_{n\lt T}
                  \frac{w_n(T)c_q(n)}{\sqrt{\phi(q)n}} x_n .
~~~

For $x=v_i$ the minorant and the nonzero integral resultant of the polynomial of $\alpha^i$ with the cyclotomic polynomial $\Phi_q$ give

~~~math
        (Ux)_q\le
              \sqrt{\phi(q)/d}\,(iH+d\ln2/T).
~~~

Indeed the product over the conjugates $z$ and the primitive roots $\zeta$ of $|z^i-\zeta|$ has log at least zero. Each log distance equals $i\ln^+|z|+\ln|1-\bar\zeta x_z^i|$ by folding. This proves the inequality after summation and it passes to the convex combination with $i$ replaced by $d^{1/8}$. Consequently the positive part taken coordinatewise has

~~~math
     \|(Ux)_+\|^2
       \ll Q^6(d^{-3/4}+d/T^2)\ll d^{-\eta}.                          \tag{5}
~~~

We use the following operator estimate for any $D\ge2$, $R\ge D^2$,

~~~math
   \left\|\left(\frac{c_q(n)}{\sqrt{\phi(q)n}}\right)_{
                   q\le D,\ 1\le n\le R}\right\|_{\rm op}^2
                    \ll \ln(2R).                                       \tag{6}
~~~

For its proof take the weighted Gram matrix using weights $w_n(N)$, $N=\lceil 2R+2\rceil$, and all $n\lt N$. Off the diagonal, summing the minorant over primitive roots of the two distinct orders $q,r$ gives an upper bound $\sqrt{\phi(q)\phi(r)}\ln2/N$ by integrality of the resultant. On the diagonal remove coincident pairs, bound their contribution after normalization by $\sum_{n\lt N}1/n$, and use the same argument on the other pairs with the nonzero integral discriminant. For nonnegative row coefficients the squared norm is therefore bounded by $O(\ln(2R)+D^2/N)$ times their squared norm. Split arbitrary real coefficients into positive and negative parts and use the lower bound on $w_n(N)$ through $R$ to get (6).

In particular $`\|U\|_{\rm op}^2\ll J`$. The squared norm on columns in $C$ is $O(J/L)$. Indeed, on multiples $n=pm$ of one excluded prime, $c_q(pm)=c_q(m)$, so these columns cost at most $O(J/p)$ by (6) applied with the full $R=T$ and the diagonal weights bounded by one. The squared operator norms for disjoint column sets add as upper bounds by Cauchy–Schwarz. Use $\sum_{p\in\mathcal P}1/p\ll1/L$.

## The lower bound on the low frequencies

We first show that for $Y\le Q^{c_2}$, with $c_2>0$ sufficiently small and absolute, and every real vector $z$ on $1\le n\lt Y$,

~~~math
       \sum_{q\le Q}\left|\sum_{n\lt Y}
               \frac{c_q(n)z_n}{\sqrt{\phi(q)n}}\right|^2
                      \gg (\ln Q)\|z\|^2.                             \tag{7}
~~~

Temporarily sum over every $q$ with weight $q^{-s}$, for $0\lt s\lt1$. Divide the Gram matrix on the $n$ coordinates by

~~~math
      Z(s)=\prod_p(1+p^{-s}/(p-1))\ge\zeta(1+s)\ge 1/s .
~~~

The first inequality follows on each Euler factor. Multiplicativity gives the local matrix entry for $`a=\mathop{\mathrm{ord}}_p m`$, $`b=\mathop{\mathrm{ord}}_p n`$ as

~~~math
  \frac{p^{-(a+b)/2}}{1+p^{-s}/(p-1)}
       \sum_{j\ge0}
        \frac{c_{p^j}(m)c_{p^j}(n)}{\phi(p^j)}p^{-sj}.
~~~

For $a=b$ the entry lies between $p^{-sa}$ and one. Indeed the numerator after scaling by $p^{-a}$ is

~~~math
          p^{-a}\sum_{j=0}^a \phi(p^j)p^{-sj}
                   +\frac{p^{-s(a+1)}}{p-1}.
~~~

For $a\lt b$ the sum before scaling equals

~~~math
    \sum_{j=0}^a\phi(p^j)p^{-sj}-p^a p^{-s(a+1)}
                =(1-p^{-s})\sum_{j=0}^a p^{(1-s)j},
~~~

so the entry is at most $2s(\ln p)p^{-(b-a)/2}$ and nonnegative. These formulas follow from $c_{p^j}(m)=\phi(p^j)$ through $j=a$, then $-p^a$ at $a+1$ and zero later.

The diagonal is thus at least $Y^{-s}$. For the off-diagonal use the Schur test with weights $n^{-1/2}$. Writing $n/m=v/u$ in lowest terms and $D(t)=\prod_{p\mid t}(2s\ln p)$, the weighted row sum at $m$ is bounded by

~~~math
     \left(\sum_{u\mid m}D(u)\right)
     \left(\sum_{v\le Y}\frac{D(v)}v\right)-1
            \le \exp(C s\ln(2Y))-1 .
~~~

Indeed the first sum is at most $\exp(2s\ln m)$ by multiplying the local sums. The second is at most $\exp(2s\sum_{p\le Y}(\ln p)/(p-1))$ and the exponent is $O(s\ln(2Y))$ by dyadic summation of the elementary prime upper bound. Thus the weighted Gram matrix before division by $Z(s)$ dominates $1/(2s)$ times the identity if $s\ln(2Y)$ is sufficiently small.

Take $s=A_0/\ln Q$ with $A_0$ a sufficiently large fixed constant. For the tail $Q^j\lt q\le Q^{j+1}$, $j\ge1$, apply (6) with $D=Q^{j+1}$ and $R=D^2$. The total weighted tail costs at most

~~~math
       C(\ln Q)\sum_{j\ge1}(j+1)e^{-jA_0}<1/(4s)
~~~

in operator norm of the Gram matrix. Choose $c_2$ small enough to meet the preceding condition on $s\ln(2Y)$, then drop the weights on $q\le Q$. This proves (7).

### Reversing the negative coordinates by one more prime

Choose $\delta>0$ so that $Y\le Q^{c_2}$ eventually. For $z$ supported on clean centers in (7), restricting the rows to $q$ prime to all the excluded primes costs at most a constant factor. Write $q=gr$ with $g$ supported on them and $r$ prime to them. Then $c_q(n)=\mu(g)c_r(n)$ on this support, and

~~~math
      \sum_g\mu(g)^2/\phi(g)
                      =\prod_{p\in\mathcal P}(1+1/(p-1))\ll1 .
~~~

Apply (7) with $z_n=w_n(T)x_n$ on $A$ and zero elsewhere. Write $y=Ux_A$, extending by zero in the input. The sum of $|y_q|^2$ through $q\le Q$ is $`\gg_\eta J\|x_A\|^2`$.

For any prime $Q\lt r\le Q^2$ we have $r\gt Y$ and eventually $r\gt4X$. Hence

~~~math
              y_{qr}=-\frac{y_q}{\sqrt{r-1}}\qquad(q\le Q).
~~~

These new rows are all distinct, since $r$ is their unique prime factor above $Q$. Moreover $\sum_{Q\lt r\le Q^2,\ r\ {\rm prime}}1/(r-1)\gg1$ by summing the [elementary prime interval bound](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides) on disjoint intervals of ratio four. Each negative coordinate through $Q$ therefore supplies a comparable sum of squares of positive coordinates through $Q^3$. We conclude

~~~math
     J\|x_A\|^2\ll_\eta \|y_+\|^2
       \ll \|(Ux)_+\|^2+\|Ux_B\|^2+\|Ux_C\|^2 .
~~~

Equations (5)–(6) and the smaller operator bound on $C$ give (4).

## Applying the two prime tests together

We use the [Frobenius pairing and the long-cutoff norm bounds (6)–(7)](prime-dilations-in-a-band-of-angular-frequencies.md#angular-tests-at-two-cutoffs). For $XH\le L/32$ and $x$ the mean over any $b'$ test primes from $\mathcal P$ they give

~~~math
   L\le -\sum_{n\lt K}w_n(K) a_n x_n,\qquad
   \|a\|^2\ll J,\qquad \|x\|^2\ll J/b'+XH.
~~~

The contribution of all nonclean centers to $`\|a\|^2`$ is $O(J/L)$ since $a_{pm}=v_p(m)/\sqrt p$ and $`\|v_p\|^2\ll J`$. Thus by Cauchy–Schwarz, then the first inequality of (4),

~~~math
      \frac{L^2}J\ll \sum_{\substack{Y\le n\lt K\\ n\ {\rm clean}}}|x_n|^2
                   +\frac{\|x\|^2}L +d^{-\eta}.
~~~

Use the second inequality of (4) on $`\|x\|^2`$ to get (1). Alternatively, for $b'\ge J^2/L^2$ and $XH\le cL^3/J$, the middle term is at most a sufficiently small multiple of $L^2/J$ after choosing $c$ small. The full prime list also works since $b\gg J^2/L^2$.

Finally suppose $H\le C_0(L/J)^3$. By the [lower bound below the degree (1)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-bound-below-the-degree),

~~~math
     \sum_{n\le D_0}|a_n|^2
              \gg_\theta H^{-1/3}\ln(1/H)\gg_{C_0,\theta} J .
~~~

Here $T\lt D_0\lt K$ eventually by the first term of (3). Apply the second inequality of (4) to $a$ with $\eta=1/4$. It transfers this lower bound up to a constant factor to $Y\le n\le D_0$. For every $X$ in the stated range, the [diagonal inequality (5)](prime-dilations-in-a-band-of-angular-frequencies.md#angular-tests-at-two-cutoffs) gives $`\|v_p\|^2\ll J+XH\ll_{C_0}J`$, even when $XH>L/32$. All excluded centers therefore cost $O_{C_0}(J/L)$, giving (2).

The remaining estimate in (3) is an upper bound on the prime averages on the surviving bands. In particular $R_0^+=o(L)$ would yield an unbounded improvement on the first term. The argument here does not establish that estimate.
