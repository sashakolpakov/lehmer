# One more binary position from a quadratic drift in contracting coordinates

## Growth at every width

Let $\alpha$ be a nontorsion algebraic unit. Let $\mathcal D\subset\mathbb R$ be any finite alphabet of at least two digits, and set

~~~math
       Y_N=\#\left\{\sum_{j=0}^{N-1}b_j\alpha^j:
                                  b_j\in\mathcal D\right\}.
~~~

For real digits that are not rational, use equality in the **full vector of conjugate readings** in this definition. For rational digits the original scalar reading suffices.

Let $S$ be any nonempty conjugation-invariant collection of roots of the minimal polynomial strictly inside the unit circle, or any such collection strictly outside. Put $s=|S|$ and $h(S)=\sum_{z\in S}|\ln|z||$.

**Theorem.** For all $N\ge1$ and all digit sets as above, with an absolute constant,

~~~math
       \boxed{\displaystyle
            \ln(Y_{N+1}/Y_N)\gg
                       \max_S\frac{1-e^{-2h(S)}}{s^{1/3}}.}          \tag{1}
~~~

In particular let $H=\ln M(\alpha)\le1$ and $r$ be the smaller of the numbers of contracting and expanding conjugates. Then

~~~math
       \ln(Y_{N+1}/Y_N)\gg H/r^{1/3}.
~~~

This is a bound on **each individual addition of one position**, including for ordinary binary sums. The proof uses uniform probability on distinct sums even if they have very different numbers of representations.

For example, arrange the absolute log moduli of the contracting roots as $h_1\ge\cdots\ge h_l$. At $H\le1$ the bound is at least an absolute constant times

~~~math
            \max_{1\le k\le l}\frac{h_1+\cdots+h_k}{k^{1/3}}
                 \asymp \max_{1\le k\le l} k^{2/3}h_k .              \tag{2}
~~~

Indeed include any missing complex conjugates, at most doubling the size, and use $\sum_{i\le k}i^{-2/3}\ll k^{1/3}$. The same bound holds on the expanding side.

## A metric for the infinite contracting orbit

Reverse the word and multiply all readings by the same power of the unit to handle expanding roots. Thus take $S$ contracting. In the real $s$-space of complex tuples indexed by $S$ with conjugate symmetry, let $C$ act by multiplying each coordinate by the corresponding root. Let $a$ be the all-ones vector. We have $|\det C|=e^{-h(S)}$. The vectors $C^j a$ span by the Vandermonde determinant, and their Euclidean norms are summable.

Choose real coordinates in which, writing $v_j=C^ja$, $`\omega_j=\|v_j\|`$ and $u_j=v_j/\omega_j$, we have

~~~math
           \sum_{j\ge0}\omega_j u_j u_j^{\mathsf T}=I_s,\qquad
                            \sum_j\omega_j=s .                      \tag{3}
~~~

Here and below $C,a$ denote the map and vector in the current coordinates. To obtain (3), minimize
$`\sum_{j\ge0}\|M C^j a\|-\ln|\det M|`$
over invertible real matrices $M$ in the original coordinates. The initial $s$ columns span, so the first term dominates a positive constant times the operator norm. The objective tends to infinity as the norm tends to infinity or the matrices stay bounded and the determinant tends to zero. Local uniform convergence gives a minimum. At that minimum use the new coordinates specified by $M$ and differentiate under further changes $I+tB$ for arbitrary symmetric $B$. Summability justifies differentiation and gives the first identity. Take the trace for the second. These are the infinite-orbit analogues of the [finite Lewis coordinates](../2026-12-19/lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word).

In these coordinates $C$ is a contraction. Indeed

~~~math
       CC^{\mathsf T}=\sum_{j\ge1}
                    \frac{\omega_j}{\omega_{j-1}}\omega_j u_j u_j^{\mathsf T}
                 \preceq \|C\| I_s .
~~~

Thus $`\|C\|^2\le\|C\|`$ and $\omega_j$ is nonincreasing. In particular

~~~math
 \begin{aligned}
     I_s-CC^{\mathsf T}&\succeq\omega_0 u_0u_0^{\mathsf T},
      \\ 1-e^{-2h(S)} &\le\mathop{\rm tr}(I_s-CC^{\mathsf T})
          =\omega_0+\sum_{j\ge1}
                      \frac{\omega_j}{\omega_{j-1}}(\omega_{j-1}-\omega_j)
                                  \le 2\omega_0 .
 \end{aligned}                                                       \tag{4}
~~~

For the first trace bound use the product of the squared singular values, all at most one. Also $\omega_0\le1$ by (3). For every $x$ we deduce

~~~math
  \|x\|^2-\|Cx\|^2
       \ge \langle Cx,(I_s-CC^{\mathsf T})Cx\rangle
       \ge \omega_0\langle Cx,u_0\rangle^2 .                          \tag{5}
~~~

The first inequality has remainder $`\|(I-C^{\mathsf T}C)x\|^2`$. Finally (3) and weighted Cauchy–Schwarz give

~~~math
                  \left\|\sum_j b_j v_j\right\|\le\sqrt{s}/2
                                  \quad (|b_j|\le1/2).                \tag{6}
~~~

## Translates in the next word

Translate and rescale the digits so the two extreme digits are $-1/2,1/2$. This preserves every cardinality. Let $X$ be the projection onto $S$ of a uniform distinct reading at width $N$. Define

~~~math
                          \delta=Y_{N+1}/Y_N-1 .
~~~

The four random vectors

~~~math
               CX\pm v_0/2,\qquad X\pm v_N/2
~~~

have pairwise total variation distances at most $\delta$. In fact before projecting they are uniform on subsets of cardinality $Y_N$ in a common set of cardinality $Y_{N+1}$. Any two subsets overlap in at least $(1-\delta)Y_N$ elements. Projection cannot increase total variation. This reasoning also applies when the projection identifies some of the readings.

A small $\delta$ has two opposite effects. Put $W=\langle CX,u_0\rangle$. The first two laws imply that the laws of $W$ and $W+\omega_0$ have distance at most $\delta$. Testing on half-lines shows that every interval of length $\omega_0$, open on one end, contains at most $\delta$ probability. Consequently $\delta>0$ and, for $\delta\le1/8$,

~~~math
                \mathbb E W^2\gg \omega_0^2/\delta^2 .                \tag{7}
~~~

Indeed cover $[-\omega_0/(8\delta),\omega_0/(8\delta)]$ by at most $1/(4\delta)+2$ such intervals. This gives probability at most $1/2$.

On the other hand compare the first and second pairs of laws using the squared norm, which takes values in $[0,s/4]$ by (6). Averaging the two signs in each pair removes the linear terms regardless of the digit distribution. Hence

~~~math
   \omega_0\mathbb E W^2
       \le \mathbb E\|X\|^2-\mathbb E\|CX\|^2
       \le \delta s/4+(\omega_0^2-\omega_N^2)/4 .                     \tag{8}
~~~

The first inequality is (5). Thus $\omega_0^3\ll s\delta^3+\omega_0^2\delta^2$. If the second term pays at least half the bound then $\delta\gg\sqrt{\omega_0}\ge\omega_0$. Otherwise $\delta\gg\omega_0/s^{1/3}$. The latter bound also holds for $\delta>1/8$. This proves (1) by (4), since $\ln(1+\delta)\gg\min(\delta,1)$.

## Keeping all roots on the circle

There is also an estimate depending on the width, valid for every finite alphabet above. If $N\ge d=\deg\alpha$, then

~~~math
        \boxed{\displaystyle
          \ln(Y_{N+1}/Y_N)\gg d^{2/3}/N .}                            \tag{9}
~~~

To prove it, reverse the word if necessary so at least half the roots are in the closed disk. Take $S$ to consist of all those roots, now including the unit circle. Put $s=|S|\ge d/2$ and let $C$ again be the action on them. Use the coordinates (3)–(6) for the **damped map** $D=e^{-1/N}C$, writing $v_j=D^ja$. This increases the negative log determinant by $s/N$. In particular (4) gives $\omega_0\gg s/N$ since $s\le N$.

For the actual digit law we still use the undamped vectors $C^ja=e^{j/N}v_j$. The norm bound for all the words involved, even at width $N+1$, is at most $e\sqrt{s}/2$ by (6). The same comparison of four translates proves (7) for $W=\langle CX,u_0\rangle$ and the upper side of (8) with the bound $e^2\delta s/4+\omega_0^2/4$. The lower side from (5) now gives

~~~math
   e^{-2/N}\omega_0\mathbb E W^2
         \le \mathbb E\|X\|^2-e^{-2/N}\mathbb E\|CX\|^2
         \ll s\delta+\omega_0^2+s/N ,
~~~

since $`\|CX\|\le e\sqrt{s}/2`$. It follows as before that

~~~math
                \omega_0^3
                     \ll s\delta^3+\omega_0^2\delta^2+s\delta^2/N .
~~~

The last term, if dominant, yields $\delta\gg\omega_0^{3/2}\sqrt{N/s}\gg\omega_0$. Thus $\delta\gg\omega_0/s^{1/3}\gg d^{2/3}/N$, proving (9). If $N<d$, the ratio is the full size of the alphabet by independence.

In fact (9) applies to the **volume** increment along any cyclic real linear orbit in dimension $d$ with absolute determinant one. Use its real invariant quotient from the eigenvalues in the closed disk, or do this after reversal and inversion. Include entire generalized eigenspaces, counting algebraic multiplicities. The projected starting vector is cyclic on the quotient, and damping gives summability even with Jordan blocks. Replace uniform distinct readings by uniform volume on the sum of the centered segments. Both end placements are translates of bodies of the same volume contained in the next body, since $|\det C|=1$ on the original space. The total variation comparison is made there before projecting. The rest of the proof is unchanged.

For distinct readings in a cyclic real orbit, (9) needs only invertibility, since multiplication by the operator preserves cardinality regardless of determinant. Neither Jordan blocks nor multiplicities require a separation bound.

## A one-step bound without the degree

Define the decreasing function
$\psi(t)=(\ln\ln(16t)/\ln(16t))^3$ for $t\ge1$. At every nontorsion algebraic unit and every width,

~~~math
 \boxed{\displaystyle
    \ln(Y_{N+1}/Y_N)\gg N^{-1/3}\psi(N)^{2/3}
          = N^{-1/3}\left(\frac{\ln\ln(16N)}{\ln(16N)}\right)^2.}      \tag{10}
~~~

Indeed suppose $d\le N$. The [degree lower bound](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#a-positive-saving-with-degree-dependence) gives $\min(1,H)\gg\psi(d)$. Take the geometric mean with weights $2/3,1/3$ of $\psi(d)d^{-1/3}$ from (1) and $d^{2/3}/N$ from (9). This cancels the degree. For $d>N$ use independence.

For the **ordinary binary alphabet** these inequalities transfer to prime cycles as follows. Write $n=\lceil\log_2 p\rceil$, $x\in\mathbb F_p^\times$ of order at least $n$, and $Y_N(x)$ for the number of distinct sums of subsets of $1,x,\ldots,x^{N-1}$. Assume $n$ sufficiently large. There are absolute $c_0,c_1>0$ such that (10) holds with $Y_N(x)$ in both of the following ranges.

1. At every input it holds for $1\le N\le c_0 n/\ln n$.
2. If some nonempty selection of the first $n$ positions has log binary count per chosen site at most $c_1\ln\ln n/\ln n$, it holds for **every** $1\le N<n$.

In the second case the same unit supplies (1) and (9) simultaneously for the whole interval, with the full alphabet ratio below the degree. Thus at every eligible prime, either **every** selection of $b$ positions has at least $\exp(c_1 b\ln\ln n/\ln n)$ distinct sums or **every** one-step gain satisfies (10). This dichotomy still allows subexponential binary growth.

### Short prefixes at every prime

Take the longest word of length $w=\lfloor c_0 n/\ln n\rfloor+1$. If it has no collisions the assertion follows. Otherwise take a nonzero relation polynomial on the word with coefficients in $`\{-1,0,1\}`$, remove any monomial factor and choose the sign for monicity. Choose a monic irreducible factor $P$ vanishing at $x$ modulo $p$. Its constant coefficient has modulus one. Write $d=\deg P<w$ and $H=\ln M(P)\le(\ln w)/2$ by Parseval and Jensen on the original relation.

This unit is nontorsion. In fact a cyclotomic factor of order $a$ would require $a\ge n$ since $x^a=1$. But for $b$ distinct prime factors of $a$ we have
$a/\phi(a)\le\prod_{j=1}^b(1+1/j)=b+1\le1+\log_2 a$,
so $\phi(a)\gg n/\ln n$. Choose $c_0$ sufficiently small to exclude this.

Every other relation $F$ on this word vanishes at a root $\alpha$ of $P$ as well. Otherwise the nonzero integer norm of $F(\alpha)$ is divisible by $p$ and has log at most

~~~math
                  d\ln w+(w-1)H\le\tfrac32 w\ln w<\ln p.
~~~

This contradiction proves the claim. Reduction gives the reverse implication, so the counts agree at every shorter width as well.

### The entire interval at slow inputs

Write $\rho$ for the small rate in the second case. By the [common lift argument](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection), a nontorsion unit polynomial vanishing at $x$ divides every row of the greatest-rank minimizing sublattice of the modular kernel at width $n$ for the objective

~~~math
        (n-\mathrm{rank}\,L)t+\ln\det L,\qquad
                      t\gg \ln(1/\rho)/\rho .
~~~

Take $c_1$ small enough that $t>\tfrac12\ln n$ for all large $n$. Any ternary relation row has Euclidean norm at most $\sqrt n$. If outside the minimizing span, adjoining it increases the log determinant by at most $\tfrac12\ln n$ and decreases the objective. Thus all such rows are in that span and vanish at the unit. Again reduction proves equality of every binary count.

In particular (1), (9) and (10) also hold on the inputs of the [two consecutive return test](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#numerical-rigidity-at-every-prime), even without the slow selection condition. There the recovered degree is $d\le 3\sqrt n/4$ and $H\le(\ln2)/2+O(\ln n/n)$. Use the norm argument above with $w=n$, since $d\ln n+(n-1)H<\ln p$ for large $n$.
