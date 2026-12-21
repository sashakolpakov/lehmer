# An Abel series for the last coordinate of a minimum volume word

## Recovering the ordinary binary minimum

For each $n\ge3$ use the [minimum log volume per fitting shift](a-power-saving-in-the-degree-at-the-minimum-shift-volume.md#minimizing-over-all-fitting-shifts), denoted here by $t_n$. Thus, with $\Delta_r(P)$ the Gram determinant of $P,XP,\ldots,X^{r-1}P$ in the Euclidean coefficient metric,

~~~math
       t_n=\min_P\frac{\ln\Delta_{n-\deg P}(P)}{2(n-\deg P)} .
~~~

Use monic integral $P$ of degree less than $n$ with unit constant coefficient and at least one nontorsion root. Choose any minimizer $G_n$, put $D_n=\deg G_n$, $r=n-D_n$, and define

~~~math
    u_n=1-\Delta_r(G_n)^{-1/r},\qquad
    v_n=1-\frac{\Delta_r(G_n)}{\Delta_{r+1}(G_n)},\qquad
    b_n=\frac{1-v_n/u_n}{n}.
~~~

These numbers use the same polynomial on both sides of the comparison. All minimizations and their ties can be resolved by integer arithmetic. A trial bounds the measure, hence the coefficients by the binomial expansion, and scores can be compared by taking integer powers. The squared length of the projection of the **last** coordinate vector off the span of all fitting shifts at length $n+1$ is $v_n$. Indeed deleting the last column from the shift matrix subtracts the outer product of the last basis vector from its row Gram matrix. The determinant lemma and the last diagonal entry of the inverse give the formula.

For $N\ge4$ let $s_N$ be the least log number of distinct ordinary binary subset sums divided by $N$, using the first $N$ powers over primes of bit length $N^2$ and multipliers of order at least $N^2$. All logs are natural.

**Theorem.** For every choice at ties we have $0\le b_n\le 1/n$. There is a finite real constant $C$ depending on the choices such that

~~~math
 \boxed{\begin{aligned}
     \sum_{n=3}^N b_n &= \ln(1/s_{N+1})+C+o(1),
     \\ \sum_{n\ge3} b_n z^n
          &=(1-z)\sum_{N\ge3}z^N\ln(1/s_{N+1})+C+o(1)
                                             \qquad(z\uparrow1).
 \end{aligned}}                                                     \tag{1}
~~~

The same constant works for both limits. In the vanishing-rate case both formulas hold unchanged for the minimum negative log collision probability per site.

In particular boundedness of the Abel sum of $b_n$ is equivalent to uniform exponential growth of ordinary subset sums at the original prime bit length with multiplier order at least that bit length. The following comparison holds **unconditionally** for the average squared projection in place of the last one. For any fixed $\eta>0$,

~~~math
      \boxed{\displaystyle
       \sum_{n\ge3}
        \frac{D_n}{n^2 t_n^{5/4}(1+|\ln t_n|)^{1/2+\eta}}<\infty .}   \tag{2}
~~~

Indeed the average squared projection off the fitting span in length $n+1$ is $D_n/(n+1)$ by its dimension. Thus it would suffice to dominate the deficit $u_n-v_n$ by a constant times

~~~math
          \frac{D_n}{n\, t_n^{1/4}(1+|\ln t_n|)^{1/2+\eta}}
~~~

in a harmonic sum after normalization by $u_n$. We do not have this domination. In fact in the vanishing-rate case the pointwise ratio to this proposed bound would diverge, as shown below.

## The cost of changing the minimizer

For each polynomial $P$ write $f_P(a)=\tfrac12\ln\Delta_a(P)$ with $f_P(0)=0$. Its increments are nonnegative and nonincreasing by shifting a monic trial to the next width. Thus $t_n$ is nonincreasing. We have

~~~math
       t_n\longrightarrow H_*=\inf_\alpha \ln M(\alpha),
~~~

where $\alpha$ ranges over nontorsion units. The lower bound follows by Jensen. For the reverse bound test each fixed minimal polynomial. Its log volume is at most $n\ln M(\alpha)+O_\alpha(\ln n)$ by the embedding Vandermonde matrix and Hadamard as in the [volume comparison](entropy-above-the-limiting-rate-and-a-stationary-carry.md#a-comparison-at-two-finite-lengths).

Eventually $t_n\le 0.31<(\ln2)/2$. For example $X^3-X-1$ has just one real root, between $1$ and $4/3$, and its other roots are a conjugate pair of modulus less than one. The [two-block estimate](a-power-saving-in-the-degree-at-the-minimum-shift-volume.md#starting-estimates) gives $f_{G_n}(D_n)\ge D_n(\ln2)/2$, so $r>D_n$ eventually. Write

~~~math
        p_n=f_{G_n}(r+1)-f_{G_n}(r),\qquad
        B_n=\frac{1-p_n/t_n}{r+1},\qquad
        R_n=1-t_{n+1}/t_n .
~~~

We have $0\le p_n\le t_n$ by concavity and $v_n=1-e^{-2p_n}$, $u_n=1-e^{-2t_n}$, giving the assertion on $b_n$. For all sufficiently large $n$,

~~~math
                  B_n\le R_n\le (1+O(1/n))B_{n+1}.                  \tag{3}
~~~

The first inequality tests $G_n$ at $n+1$. For the second let $a=n+1-D_{n+1}$ and use $G_{n+1}$ at $n$. Deleting its final shift loses at least $p_{n+1}$, so

~~~math
       t_n-t_{n+1}\le \frac{t_{n+1}-p_{n+1}}{a-1}.
~~~

Divide by $t_n\ge t_{n+1}$ and use $a>(n+1)/2$. In particular $B_n,R_n=O(1/n)$. Summing (3) from any large $K$ to any $N\ge K$ gives

~~~math
      0\le\sum_{n=K}^N\left(\ln(t_n/t_{n+1})-B_n\right)\ll 1/K .    \tag{4}
~~~

Indeed the changes $B_{n+1}-B_n$ telescope and the quadratic errors sum to $O(1/K)$. This bound allows arbitrary changes of minimizing polynomial at consecutive widths.

## Summable dimension terms

First suppose $t_n\to0$. Use $h_n=H_{G_n}$, $Y_n=n(t_n-h_n)$ and $L_n=\ln(1/t_n)$. Then

~~~math
             p_n-h_n=O\left(\frac{Y_n}{nL_n}\right).                 \tag{5}
~~~

Indeed the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) from $\lfloor r/2\rfloor$ to $r$ bounds the increase in the excess by $O(D_n+Y_n/L_n)$. Use $D_n L_n\ll Y_n$ and concavity to bound its next increment by this quantity divided by $\lceil r/2\rceil$. Thus $t_n-p_n\sim Y_n/n$. By the [power saving (1)](a-power-saving-in-the-degree-at-the-minimum-shift-volume.md#minimizing-over-all-fitting-shifts),

~~~math
          \frac{D_n}{n}\ll\frac{t_n^{1/4}}{\sqrt{L_n}}(t_n-p_n).
                                                                         \tag{6}
~~~

The summand of (2) is now $O(B_n/L_n^{1+\eta})$. By (3), $B_n\le L_{n+1}-L_n=O(1/n)$. Integral comparison with $x^{-1-\eta}$ on the consecutive intervals $[L_n,L_{n+1}]$ proves (2). Also $u_n-v_n\asymp t_n-p_n$, so the ratio in the question after (2) would be at least a constant times $L_n^{1+\eta}$.

If instead the limit is positive, (4) gives $\sum_n B_n<\infty$. The first $D_n$ shifts alone give

~~~math
       r(t_n-p_n)\ge f_{G_n}(D_n)-D_n p_n
                  \ge D_n((\ln2)/2-0.31)
~~~

eventually by concavity. This proves (2) in that case too. The displayed estimate for the first $D_n$ shifts holds in both cases.

## The tail of the approximation

We can estimate the error directly without using the stronger degree estimate (6). The first $D_n$ shifts give $D_n/n\ll t_n-p_n$. Replacing $r+1$ by $n$ in $B_n$ decreases it by at most $(D_n/n)B_n\ll t_n B_n$. For $0\le p\le t\le0.31$ with $t>0$,

~~~math
     (1-p/t)e^{-2t}\le\frac{e^{-2p}-e^{-2t}}{1-e^{-2t}}
                   \le 1-p/t .
~~~

The first inequality follows by integration and the second by concavity of $1-e^{-2x}$. Thus $0\le B_n-b_n\ll t_n B_n\le t_n-t_{n+1}$ up to an absolute constant, by (3). With (4) this gives, for all sufficiently large $K$,

~~~math
    \boxed{\displaystyle
      0\le \sum_{n\ge K}\left(\ln(t_n/t_{n+1})-b_n\right)
                       \ll K^{-1}+t_K-H_* .}                         \tag{7}
~~~

All the summands are nonnegative. The tail estimate also holds with $K^{-1}+t_K$ on the right, involving only the current calculation.

## Passing to ordinary subset counts

In the vanishing case, the global first slope $a_n$ over nontorsion units satisfies $a_n\le t_n$. Conversely at a unit attaining $a_n$, the [interval theorem](the-first-slope-on-an-arbitrary-set-of-active-positions.md#the-interval-theorem) gives a polynomial with a nontorsion root, degree $o(n)$ and fitting log volume $na_n+o(na_n)$. Hence $t_n\sim a_n$. The [global comparison](the-global-binary-minima-agree-to-first-order.md#the-comparison) now gives $s_n\sim t_n$ and the same asymptotic for the collision minimum.

In the positive case $s_n$ has a positive limit. Indeed the [partition argument](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) identifies this minimum for large $n$ with the minimum at nontorsion units. That minimum converges to the infimum of the individual limiting rates. Each rate is the infimum of the fixed-unit normalized counts by subadditivity, which gives the lower bound at each width, and testing each fixed unit gives the reverse limit inequality. Positivity follows from the [truncated Gaussian lower bound (4)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) at $`H_*>0`$.

Thus $\ln(s_n/t_n)$ converges to a finite constant in either case. Summing (7) proves the first part of (1). For the second multiply the partial sums by $(1-z)z^N$ and sum over $N\ge3$. The weighted mean of a sequence tending to zero tends to zero by dropping a fixed initial segment and bounding the tail uniformly. This proves the Abel formula. The [equivalence with ordinary growth at the original prime width](the-abel-series-of-the-delay-at-an-intrinsic-width.md#two-minima-and-a-positive-series) gives the stated criterion. The uniform lower bound remains open.
