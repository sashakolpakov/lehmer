# The same residues at every time through a quadratic length

## Counting whole trajectories

Use the [zero intersection test](a-sharp-threshold-for-two-nonzero-differences-in-one-prime-cycle.md#a-zero-intersection-test). At width $n$ take every prime $p$ of bit length $n^4$ and every $x$ of order at least $n^3$ modulo $p$. Write

~~~math
 B=2^n,\qquad
 A=\left\{\sum_{i=0}^{n-1}a_i x^i:0\le a_i\lt B,\quad a_i\in\mathbb Z\right\},
 \qquad D=A-A .
~~~

Keep inputs having at least one digit collision, $|A|<B^n$. For integers $r\ge0$ put

~~~math
          W_r=\bigcap_{j=0}^r x^{-j}D,\qquad
          I_r=D\cap x^{-r}D .
~~~

Thus $W_r$ counts starting residues that work at **every** time through $r$, while $I_r$ checks just the endpoints. Words may change at each time. Use maxima over the retained inputs, assigning value one to a maximum count over an empty list.

**Theorem.** Write $`H_*`$ for the infimum of log Mahler measure over nontorsion algebraic units. For every fixed $c\ge0$ and every sequence $r/n^2\to c$,

~~~math
 \boxed{\displaystyle
   \lim_{n\to\infty}\frac{\log_2\max |W_r|}{n^2}
    =\lim_{n\to\infty}\frac{\log_2\max |I_r|}{n^2}
    =\left(1-\frac{c H_*}{\ln 2}\right)_+.}                          \tag{1}
~~~

Convergence is uniform for $r=\lfloor cn^2\rfloor$ with $c$ in each fixed compact interval.

In particular, the original positive gap is equivalent to finding **any** fixed $\epsilon>0$ such that

~~~math
                  |W_{n^2}|\le 2^{(1-\epsilon)n^2}                  \tag{2}
~~~

at every retained input, even at just arbitrarily large widths. The same is true for $I_{n^2}$. For a positive gap one only needs a loss at a single fixed length. If the gap fails, then for any fixed $C>0$ and every sufficiently large width, one input has at least $2^{(1-o(1))n^2}$ residues each staying in $D$ through **all** $\lfloor Cn^2\rfloor$ steps. The trivial bound $|D|\le(2B-1)^n$ has the same leading exponent.

## Counting two endpoints

Take a primitive irreducible factor $P$ vanishing at $x$ of a nonzero short collision polynomial, of degree $d<n$, positive leading coefficient $a$, root $\alpha$ and $H=\ln M(P)$. As in the [upper bound for a nonzero meeting](a-sharp-threshold-for-two-nonzero-differences-in-one-prime-cycle.md#the-upper-bound-for-every-nonzero-meeting), the root is nontorsion and all required comparisons lift to $\alpha$ for $r\le n^3/2$. Choose signed words $g,f$ for $y,x^r y$ at each $y\in I_r$, with digits of magnitude below $B$.

Suppose $r\ge n$. Differences between the $g$ words give nonzero values $z$ at $\alpha$ for distinct residues and the corresponding differences of $f$ give $\alpha^r z$. At each embedding put $R_\sigma=\max(1,|\sigma\alpha|)$. The argument for (3) there gives

~~~math
      |\sigma z| R_\sigma^{r-n}\le 2nB,\qquad
                          |N(z)|\ge a^{r-n}.
~~~

In the real embedding space scale each coordinate by $R_\sigma^{r-n}$. The diameter of the first readings is at most $`2\sqrt d\, nB`$ and their separation is at least $`\sqrt d\,\exp((r-n)H/d)`$ by the product bound. Complex pairs count twice in the squared norm. Thus packing balls about the points gives

~~~math
           \ln |I_r|\le (d\ln B-(r-n)H)_++d\ln(1+4n).                \tag{3}
~~~

Since $`H\ge H_*`$, this proves the upper side of (1), using the trivial bound for $r<n$.

## A uniform interpolation estimate

We will use a monic irreducible integer polynomial $P$ of degree $d\ge2$, with roots $z_i$ and $H\le\ln 2$. Write $R_i=\max(1,|z_i|)$. Uniformly in $i$,

~~~math
       \boxed{\displaystyle
        \left\|\frac{P(X)}{X-z_i}\right\|_{\rm coeff,\infty}
                     \le \exp(C_0\sqrt d\ln(2d))=:Q_d .}             \tag{4}
~~~

In particular this costs $o(d)$ in the logarithm. Keeping the individual denominators in interpolation will also be important.

For a direct proof set $u_i=z_i/R_i^2$ and $s=1-1/d$. We have

~~~math
       |1-u_i\bar u_j|\ \ge\ \frac{|z_i-z_j|}{R_iR_j},
               \qquad |1-s w|\ge\sqrt s\,|1-w|\quad(|w|\le1).
~~~

The first follows from $|1-u\bar v|^2-|u-v|^2=(1-|u|^2)(1-|v|^2)$ when the roots are on the same side of the unit circle, with inversion for outside roots. For opposite sides it is equality. The second follows by squaring.

Expanding the logarithms in absolutely convergent series gives

~~~math
 \begin{aligned}
     \sum_{k\ge1}\frac{s^k}{k}\left|\sum_i u_i^k\right|^2
         &=-\sum_{i,j}\ln|1-su_i\bar u_j|
         \\ &\le d\ln d-\tfrac12d(d-1)\ln s+
               2(d-1)H-\ln|\mathop{\mathrm{disc}}P|
         \\ &\ll d\ln(2d).
 \end{aligned}
~~~

Here the nonzero discriminant is an integer. Removing one term from the power sum preserves the last bound, by the squared triangle inequality and $\sum s^k/k=\ln d$. For $|\zeta|=1$ we have $|\zeta-z_j|=R_j|1-u_j\bar\zeta|$. Consequently

~~~math
 \begin{aligned}
     \sum_{j\ne i}\ln|\zeta-z_j|
       &\le H-\tfrac{d-1}{2}\ln s+
                    \sum_{j\ne i}\ln |1-su_j\bar\zeta|
       \\ &\le H+O(1)+O\left(\sqrt{d\ln(2d)}\sqrt{\ln d}\right)
 \end{aligned}
~~~

by Cauchy–Schwarz in the logarithmic series. Taking Fourier coefficients on the circle proves (4).

## A common set of integral starting points

First work on **any** retained input for which the factor used in (3) satisfies $H<\ln 2$. It is monic, its constant term is a unit, and $d\ge2$. Use this polynomial in (4).

Embed the order $\mathbb Z[\alpha]$ by the conjugates of $\alpha$, using one real axis for each real embedding and one complex plane per conjugate pair. Consider the box of intervals and disks

~~~math
  \mathcal B_r=\left\{y:
      |y_i|\le \frac{B |P'(z_i)|}{2d Q_d}\,R_i^{-r}
                           \quad(1\le i\le d)\right\}.                \tag{5}
~~~

Conjugate coordinates are understood. For a point of the order in this box, each $\alpha^j y$ is integral in the order. Its unique polynomial representative of degree below $d$ is

~~~math
                  \sum_i \frac{z_i^j y_i}{P'(z_i)}
                                      \frac{P(X)}{X-z_i}.
~~~

For **every** $0\le j\le r$ its coefficients are bounded by $B/2$ using (4) and (5). Thus its reduction lies in $D$. Moreover distinct starting points have distinct reductions by the short norm test, since the difference has degree below $d$ and coefficients bounded by $B$. This gives actual residues of $W_r$.

The order has covolume $`2^{-s_2}\sqrt{|\mathop{\mathrm{disc}}P|}`$ in these coordinates, where $s_2$ is the number of complex pairs. Some translate of $\tfrac12\mathcal B_r$ contains at least its volume divided by this covolume in lattice points, by integration over one cell. Subtract one such point to put them all in $\mathcal B_r$. Using $`\prod_i|P'(z_i)|=|\mathop{\mathrm{disc}}P|`$, we conclude

~~~math
 \begin{aligned}
      \ln|W_r|
       &\ge d\ln B-rH+\tfrac12\ln|\mathop{\mathrm{disc}}P|
                       -d\ln(2d Q_d)-O(d)
       \\ &\ge d\ln B-rH-O(d^{3/2}\ln(2d)).
 \end{aligned} \tag{6}
~~~

Using the product of the interpolation denominators avoids any loss from the smallest derivative.

## Comparing the counts on the very same input

At every sufficiently large width and for each retained input separately,

~~~math
     \boxed{\displaystyle
     0\le\ln |I_r|-\ln|W_r|\ll n^{3/2}\ln n
                       \qquad(n^2\le r\le n^3/2).}                  \tag{7}
~~~

In fact for $H<\ln 2$ the argument works throughout $0\le r\le n^3/2$ and gives

~~~math
    \ln |W_r|,\ \ln |I_r|
          =(d\ln B-rH)_++O\big(n\ln n+d^{3/2}\ln(2d)\big).
~~~

Indeed compare (3) and (6), using $\ln |W_r|\ge0$. At $r<n$ bound $I_r$ by $D$. Scale each embedding of its signed words by $R_\sigma^{-n}$. This gives diameter at most $`2\sqrt d\,nB`$ and separation at least $`\sqrt d\,e^{-nH/d}`$ by integrality of the norm, hence $\ln |D|\le d\ln B+nH+d\ln(1+4n)$ as required.

If $H\ge\ln2$ and $r\ge n^2$, then $(r-n)H\ge(n-1)\ln B\ge d\ln B$, so (3) already gives $\ln |I_r|\ll n\ln n$. This proves (7). In particular the loss in passing to all intermediate visits is subexponential in $n^2$ even without changing the prime or multiplier.

## Passing to the limit

Choose any fixed nontorsion unit $\beta$ with log measure below $0.35$. By the [simultaneous degree and prime construction](a-sharp-threshold-for-two-nonzero-differences-in-one-prime-cycle.md#a-simultaneous-converse), at every sufficiently large $n$ there is a unit $\alpha$ of degree $d=n-O_\beta(1)<n$ and fixed log measure $H\le\ln M(\beta)$, and a retained reduction $x$ of $\alpha$. Use its minimal polynomial in (6).

Since zero always qualifies, take the positive part of the lower bound. Divide by $n^2\ln 2$ and let the log measure of $\beta$ approach $`H_*`$. This proves (1), since $W_r\subseteq I_r$. The errors after division tend to zero uniformly for $r\le Cn^2$ at fixed $\beta$, and replacing its height by the infimum in the bound costs at most $`C(\ln M(\beta)-H_*)/\ln2`$. This proves the uniformity assertion as well.

At $r=n^2$ the [degree-dependent lower bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) in (3) gives an unconditional saving $\epsilon_n\gg(\ln\ln n/\ln n)^3$ in (2). A saving bounded away from zero is still missing.

## Almost the full exponent with smaller digits

Let $B=B(n)$ now be any sequence of integers tending to infinity with $B\le2^n$. Use the same definitions of $A,D,W_r,I_r$, retaining inputs with $|A|<B^n$. Given any fixed nontorsion unit $\beta$ with log measure below $0.35$, there is a fixed $H\le\ln M(\beta)$ and, at each sufficiently large width, **one** retained input such that simultaneously for $0\le r\le n^3/2$,

~~~math
   \boxed{\displaystyle
   \ln |W_r|,\ \ln |I_r|
             =(n\ln B-rH)_++O_\beta(n).}                             \tag{8}
~~~

The implicit constant is independent of the digit range and the time.

To prove this, recall the [construction by taking roots](two-copies-of-a-proper-digit-box-at-a-fixed-shift.md#why-factorial-widths-suffice). A fixed unit $\theta$ of degree $e$ and log measure $H\le\ln M(\beta)$ gives a unit $\alpha$ with

~~~math
          m=\lfloor (n-1)/e\rfloor,\qquad
          \alpha^m=\theta,\qquad [\mathbb Q(\alpha):\mathbb Q]=me=d .
~~~

Its minimal polynomial is $P_\theta(X^m)$. This has fixed coefficient bound independent of $m$, and hence gives a collision once $B$ is sufficiently large. Choose $p,x$ by the same prime and order argument as before. Since $e$ is fixed, we may assume $m>e$.

Sort the powers of $\alpha$ by their indices modulo $m$. This writes each lifted signed word uniquely as a sum

~~~math
              \sum_{i=0}^{m-1}\alpha^i y_i,\qquad
           y_i\in\mathbb Z[\theta] ,
~~~

where uniqueness refers to the values $y_i$, by the relative degree. Each $y_i$ uses either $e$ or $e+1$ digits at $\theta$ since $1\le n-d\le e$. At time $j$ the term indexed by $i$ moves to position $(i+j)\bmod m$ and its value there becomes $\theta^{\lfloor(i+j)/m\rfloor}y_i$. Write

~~~math
             q_i=\lfloor (i+r)/m\rfloor,\qquad
                        \sum_{i=0}^{m-1}q_i=r .
~~~

For a lower bound choose the $y_i$ independently in the lattice of the fixed order $\mathbb Z[\theta]$ using (5) in degree $e$ at time $q_i$. All their required powers have representatives with $e$ signed digits by interpolation. The positions at every time form a permutation, and the initial words use only the first $d$ powers so different tuples have different reductions. By (6) and the zero choice this gives

~~~math
          \ln |W_r|\ge\sum_i (e\ln B-q_i H)_+-O_\beta(m).
~~~

Conversely every endpoint comparison lifts. In each position both $y_i$ and $\theta^{q_i}y_i$ then have representations with at most $e+1$ digits. The packing proof of (3) in fixed degree $e$, with word length $e+1$, bounds the log count of possible $y_i$ by $`(e\ln B-q_iH)_++O_\beta(1)`$, including for $q_i<e+1$ by packing at time zero. Multiplying these bounds gives the opposite estimate for $I_r$. The $q_i$ differ from $r/m$ by less than one, so the sum differs from $`(d\ln B-rH)_+`$ by at most $mH$. Finally $(n-d)\ln B=O_\beta(n)$, proving (8).

In particular, if $`H_*=0`$, for **every** fixed $C>0$,

~~~math
        \lim_{n\to\infty}
            \frac{\ln\max |W_{\lceil Cn\ln B\rceil}|}{n\ln B}=1 .     \tag{9}
~~~

Indeed first fix $\beta$ of arbitrarily small log measure, then let $n$ grow. The upper bound is $(2B-1)^n$. At $B=n$ this improves the [separate intersection lower bounds](a-sharp-threshold-for-two-nonzero-differences-in-one-prime-cycle.md#linear-digit-range-and-many-simultaneous-meetings) to $n^{(1-o(1))n}$ starting residues common to all the times. Conversely at $B=n$ a positive gap forces only zero for any fixed $`C>2/H_*`$ eventually. Thus any fixed loss from the full exponent for one $C$ at arbitrarily large widths suffices.
