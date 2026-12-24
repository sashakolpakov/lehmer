# The number of small binary sumsets below the growth scale

## The change at one

Take a list $`y=(y_0,\ldots,y_{n-1})`$ in an abelian group. For a set of positions $I$ put

~~~math
    A(I)=\sum_{i\in I}\{0,y_i\},\qquad S(I)=\ln|A(I)|,\qquad
    C(I)=\Pr\left(\sum_{i\in I}B_i y_i=\sum_{i\in I}B'_i y_i\right)
~~~

with independent fair bits. Write $h=S([0,n))/n$. Assume $h\to0$. Use a uniform $b$-set $I$ and set

~~~math
    L=\ln(nh/b)\longrightarrow\infty,\qquad
    L=o(b),\qquad d=\frac{\tau b\ln2}{L},\qquad
    F(\tau)=
      \begin{cases}
        \ln\tau & 0<\tau\le1,
        \\ \tau-1 & \tau\ge1 .
      \end{cases}
~~~

Here $\tau>0$ is fixed and all logs are natural. Assume $h L\to0$. Under the list hypotheses below, for **any** statistic $-\ln C(I)\le U(I)\le S(I)$ we have

~~~math
 \boxed{\displaystyle
    \frac1b\ln\Pr\{U(I)\le d\}
          =-L-\ln L+\ln(\ln2)+F(\tau)+o(1).}                         \tag{1}
~~~

Examples include log support, Shannon entropy and negative log collision probability. The scale $b$ is small compared to $nh$, and the allowed log support is small even compared to $b$. The formula identifies the constant after the two diverging terms.

The two branches have explicit constructions. Use a short interval and allow some positions outside it. Giving a fraction $a$ of the budget $d$ to these outside positions changes the exponent per site by $\ln(1-a)+a\tau$. Its maximum is at zero for $\tau\le1$ and at $1-1/\tau$ for $\tau>1$. We prove below that no other arrangement improves this exponent. The [fixed-scale mask counts](../2026-12-19/counting-and-covering-masks-with-small-subset-sums.md#the-number-at-a-fixed-size) and the [fixed moments](../2026-12-19/higher-collision-moments-on-one-random-mask.md#how-rare-are-masks-with-many-collisions) concern different size ranges.

### Lists covered by the formula

We use the following hypotheses.

* The binary equality partition on the list agrees with that on the first $n$ powers of a nontorsion algebraic unit. Its degree $f$ and log Mahler measure $H$ satisfy $H\sim h$ and $f\ln(4n)=o(b/L)$.
* The sample parameters satisfy the limits stated above.

In fact only the [growing moment bound (1)](a-relative-error-for-growing-collision-moments-on-one-set.md#a-generating-function-at-a-growing-power) at $H\sim h$ and the upper bound $S([0,m))\le mH+o(b/L)$ for the lengths used below are needed for (1). The prefix bound follows from the [embedding boxes](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#theorem-and-applications) with error at most $f\ln(4n)$.

In particular suppose uniform exponential growth fails. Take the [minimizers and retained integer strides (4)–(8)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#a-common-sample-size-for-almost-every-stride) in every sufficiently large band outside the stated exceptional indices. Use $`y_i=x^{ri}`$ at the original prime, where $r$ is any retained stride. With $s$ the original minimum log count per position, put

~~~math
     W=\tfrac12\ln(1/s),\qquad T=\sqrt W\ln W,\qquad
     b=\lfloor n\sqrt s\,e^{-T}\rfloor .
~~~

Here $h$ is computed at $x^r$. The powered lift has $`H\gg\sqrt s\,e^{-T/4}`$ and $H\le h\le2\sqrt s$. Its degree is at most the original degree, so $f\ln(4n)\ll ns^{13/12}=o(b/W)$ by the [degree bound (4)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). Consequently $H\sim h$ by the box bound, $3T/4-O(1)\le L\le T+O(1)$ and all hypotheses hold uniformly.

## Upper bound by a growing moment

Let $N$ be the number of contributing $b$-sets. For any integer $k\ge1$ and $z>0$,

~~~math
          N z^b e^{-kd}\le \sum_{J\subseteq[0,n)} z^{|J|} C(J)^k .
~~~

Fix $`0<\epsilon<1/4`$ and take

~~~math
     k=\left\lceil(1+\epsilon)
                 \max\left(\frac b d,\frac{L}{\ln 2}\right)\right\rceil,
                     \qquad z=(1-\epsilon)kH .
~~~

By the growing moment bound the log of the right side is $`O_\epsilon(n z2^{-k})=o(b)`$, since $`k=O_{\epsilon,\tau}(L)`$ and $e^L2^{-k}\le e^{-\epsilon L}$. With $v=kd/b$ this gives

~~~math
      \frac{\ln N}{b}
           \le\ln\frac d{bH}+v-\ln v-\ln(1-\epsilon)+o(1).
~~~

First let the list parameters tend to their limits, then let $\epsilon\downarrow0$. We have $v\to\max(1,\tau)$ in this order. Subtract $\ln\binom nb/b=1+\ln(n/b)+o(1)$, using $b/n\to0$. This proves the upper bound in (1).

## Lower bound by a segment and outside sites

Fix $`0\le a<1`$. Put

~~~math
      l=\left\lfloor\frac{a d}{\ln2}\right\rfloor,\qquad
      m=\left\lfloor\frac{(1-a)d-f\ln(4n)}{H}\right\rfloor .
~~~

If using the abstract prefix condition replace the subtracted term by its error bound. We have $m/b\to\infty$ since $hL\to0$, and

~~~math
      \frac mn\sim(1-a)\tau\ln2\,\frac{e^{-L}}L .
~~~

Choose $b-l$ sites in the first $m$ and $l$ sites elsewhere. Every such set has $S(I)\le d$. Since $l/b\to0$,

~~~math
 \begin{aligned}
   \frac1b\ln\frac{\binom m{b-l}\binom{n-m}l}{\binom nb}
       &=\ln(m/n)+(l/b)\ln((n-m)/m)+o(1)
       \\ &=-L-\ln L+\ln(\tau\ln2)+\ln(1-a)+a\tau+o(1).
 \end{aligned}
~~~

The first line uses Stirling's formula and the vanishing binary entropy of $l/b$. In the second, the rounding in $l$ costs $O(L/b)=o(1)$. Optimizing over $a$ proves (1). By monotonicity and continuity it also holds with $\tau$ replaced by any sequence tending to a positive constant.

## How many bits can be removed at nearly full cost?

Here take $U=S$. For $`0<x<\tau`$ let $l=\lfloor x b/L\rfloor$. Let $`E_{x,\eta}`$ be the event that some $l$ sites $D\subseteq I$ satisfy

~~~math
              S(I)-S(I\setminus D)\ge (1-\eta)l\ln2 .
~~~

The maximum possible drop is $l\ln2$. The following conditional exponent holds under the list hypotheses. The displayed limit means the same answer for upper and lower limits in the list parameters.

~~~math
 \boxed{\displaystyle
      \lim_{\eta\downarrow0}\lim_{n\to\infty}
        \frac1b\ln\Pr(E_{x,\eta}\mid S(I)\le d)
                = x+F(\tau-x)-F(\tau).}                              \tag{2}
~~~

The exponent is zero up to $`x=(\tau-1)_+`$ and strictly negative above that point. Zero here concerns the exponential scale and does not assert convergence of the conditional probability to one.

For the upper bound, removing the $l$ sites leaves a $(b-l)$-set of log count at most $d-(1-\eta)l\ln2$. For a uniform $I$ take a union bound over the $\binom bl$ choices by indices in a random ordering. Each remaining set is uniform and $\ln\binom bl=o(b)$. For this new size $L'=L+o(1)$, the parameter in (1) tends to $\tau-(1-\eta)x$, and the factor $(b-l)/b$ saves $x+o(1)$ on the leading negative term $-L'$. Divide by the probability in (1) and let $\eta\downarrow0$.

For the converse we need an estimate on random additions outside a segment.

### Adding outside positions

Let $B$ be any nonempty finite set in the group generated by the list, with $`\ln|B|\le C_0 l`$ for a fixed constant $`C_0`$. Let $O$ be a uniform $l$-set of positions outside the first $m=o(n)$, with $l\asymp b/L$. For each fixed $\eta>0$,

~~~math
    \Pr\{\ln|B+A(O)|<\ln|B|+(1-\eta)l\ln2\}\le e^{-c_\eta l}          \tag{3}
~~~

for large lists, where the constant may depend on $`C_0`$. For this argument we may use the algebraic group when the list is given by a lift. In the application $B$ is itself a binary sumset on disjoint sites, so every support size used in the argument is preserved by reduction.

Use normalized Haar measure and set $`w_i(\chi)=(1+\Re\chi(y_i))/2`$ and $`g(\chi)=\mathbb E_O\prod_{i\in O}w_i(\chi)`$. For each fixed positive integer $v$,

~~~math
                    \int g^v\le 2^{-vl}\exp(o(l)).                    \tag{4}
~~~

To see this, draw $v$ independent sets and denote their union by $J$. Repeated factors can be omitted since $`0\le w_i\le1`$. Conditional on $`|J|=j`$ the union is uniform. Write $`Z_V(z)`$ for the signed return polynomial on the entire outside set $V$, with coefficient at $z^k$ equal to the number of words with digits $0,\pm1$, support size $k$ and zero reading. Expanding the product gives

~~~math
       \mathbb E\left[\int\prod_{i\in J}w_i\ \middle|\ |J|=j\right]
           \le 2^{-j} Z_V\left(\frac{vl}{2(n-m)}\right)
           \le 2^{-j}\exp(o(l)).
~~~

The first inequality uses the inclusion probabilities of a uniform set. For the second put $t=vl/(n-m)=o(H)$, and use $1+t\cos\theta\le e^{t\cos\theta}$ and [the quadratic bound (2)](a-relative-error-for-growing-collision-moments-on-one-set.md#two-estimates-for-one-character). Its log cost is $O(nt^2/H)=o(l)$. The number $vl-j$ of repeats has $\mathbb E 2^{vl-j}\le(1+vl/(n-m-l+1))^{vl}=\exp(o(l))$ by exposing draws successively within each set. This proves (4).

Let $\nu$ be uniform probability on $B$. The expected collision probability of the sum of an independent draw from $\nu$ and a fair binary sum on $O$, conditional on $O$ and then averaged, is at most

~~~math
        \int|\widehat\nu|^2 g
            \le |B|^{-1+1/v}\,2^{-l}\exp(o(l))
~~~

by Hölder, (4), $`\|\widehat\nu\|_\infty\le1`$ and Parseval. Choose a fixed $v>1$ with $`C_0/v<\eta\ln2/2`$. Since the collision probability is at least the reciprocal of the support size, Markov's inequality gives (3).

### Attaining the conditional exponent

For $`x\ge(\tau-1)_+`$ use the segment construction with $a=x/\tau$. For each choice of the inside positions take $B$ to be their sumset. Its log size is $O(l)$. By (3) a fraction $1-o(1)$ of choices outside give the required drop. The count divided by the total from (1) has exponent

~~~math
        x+\ln(\tau-x)-F(\tau)=x+F(\tau-x)-F(\tau)
~~~

since $\tau-x\le1$. When $`0<x<\tau-1`$, take the optimal $a=1-1/\tau$ instead. Apply (3) with a sufficiently small fixed error so that the total shortfall from a full bit per outside position is at most $\eta l\ln2$. Removing any $l$ of these outside positions then suffices, since the others can contribute at most one bit each. The conditional exponent is zero. This proves (2).

## A sufficient inequality entirely in the prime cycle

Use the minimizers, retained strides and sample size given above. All quantities in this test use binary counts, integer steps and the prime. In particular $h=S([0,n))/n$ at the chosen stride. At $\tau=1$ the remaining positive estimate can be formulated as follows.

Find constants $\epsilon>0$ and sufficiently small $`s_0>0`$ and a set of dyadic indices with divergent sum of reciprocals such that for every sufficiently large index $j$ in that set, at $n=2^j$ either $`s\ge s_0`$ or some minimizing pair and some retained stride with $L>0$ give

~~~math
 \boxed{\displaystyle
   \#\{ I: |I|=b,\ |A(I)|\le 2^{b/L}\}
       \ \ge\ \binom nb
         \left(\frac{(1+\epsilon)\ln2}{L e^L}\right)^b .}            \tag{5}
~~~

The segment construction reaches this scale with $1-o(1)$ in place of $1+\epsilon$ on the bands that would occur under failure. Formula (1) rules out the gain in (5) on all those bands. Thus proving (5) would establish uniform growth. Conversely uniform growth gives the alternative $`s\ge s_0`$. The need for a fixed positive gain **per position** is still open.

## A test using separated sets of positions

Here is an alternative to counting the $b$-sets in (5) directly. Keep $\tau=1$, so $d=b\ln2/L$. Pick a constant $`0<\rho\le1`$ and set $m=\lfloor\rho d/h\rfloor$. Suppose $\mathcal A$ consists of $m$-sets of positions with $S(A)\le d$ and that distinct members satisfy $`|A\cap A'|\le v m`$ for a fixed $`0<v<\rho`$. Then under the list hypotheses,

~~~math
             \boxed{\displaystyle
                        |\mathcal A|\le\rho^{-b}\exp(o(b)).}           \tag{6}
~~~

More generally, for **any** law on such $m$-sets with no separation assumption, two independent draws satisfy

~~~math
             \Pr\{|A\cap A'|>v m\}\ge \rho^b\exp(-o(b)).              \tag{7}
~~~

Indeed choose $A$ and then a uniform $b$-subset of it. Its log support is at most $d$. The chance that two independent outputs coincide is at least $1/N$ by Cauchy–Schwarz, where $N$ is the total number of qualifying $b$-sets. Conditional on $A,A'$ this chance is $`\binom{|A\cap A'|}b/\binom mb^2`$. Therefore

~~~math
       \mathbb E\left(\frac{|A\cap A'|}m\right)^b
           \ge \frac{\binom mb}{N}
           =\rho^b\exp(o(b)).
~~~

The last step uses (1) and $b/m\to0$. Removing a contribution at most $v^b$ proves (7). Use the uniform law and separation to get (6).

For example, in the same dyadic test as (5), take any fixed $`0<\eta<1/3`$. It would suffice to produce

~~~math
 \begin{gathered}
    m=\lfloor(1-\eta)d/h\rfloor,\qquad
    |\mathcal A|\ge\left(\frac{1+\eta}{1-\eta}\right)^b,
    \\ S(A)\le d,\qquad
    |A\cap A'|\le(1-2\eta)m\quad(A\ne A').
 \end{gathered}                                                       \tag{8}
~~~

These requirements on a family would contradict (6). Every interval of the required length meets the individual support test on the failure bands by the prefix estimate and translation. The intervals alone allow only $`O_\eta(n/m)`$ separated choices, whose log is $`O_\eta(L+\ln L)=o(b)`$. The open step in (8) is to produce exponentially many separated choices on the scale $b$.
