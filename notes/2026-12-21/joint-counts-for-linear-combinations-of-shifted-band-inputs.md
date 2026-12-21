# Joint counts for linear combinations of shifted band inputs

Use the notation and assumptions of [the one-band addition bound (9)](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#addition-within-a-single-band). Thus $p$ is an odd prime, $x$ is nonzero modulo $p$, the width $n$ is even, $q=k/n$, $E=k\Delta$ and $z_0=q\ln2$, where $\Delta$ is the half-bit deficit. Take $L\ge2$ with $\Delta\ln(2+L)$ sufficiently small. Write $G=E\ln(2+L)$ and set

~~~math
  S_I(u)=\sum_{t\in I}\sin^2(\pi u x^t/p).
~~~

For the set $B$ constructed there inside the band $n/4\le|T(u)|\le n/3$, the initial segment $U=[0,m)$ has $m=n/4+O(G/q)$, and

~~~math
       \log_2|B|=\log_2 p-qm/2+O(G),\qquad
       S_U(b)\ll G/(qL^2)\quad(b\in B).                              \tag{1}
~~~

All powers and ranks below are taken modulo $p$. Choose $r$ independent uniform inputs $b_i\in B$. Write $u_i=x^{s_i} b_i$ for integer shifts $s_i$ such that the intervals $U_i=U-s_i$ lie in one interval of length $2n$.

## The growth from two shifts

For $0\le s\le 2n-m$,

~~~math
 \boxed{\log_2|B+x^s B|
          =\log_2|B|+q\min(s,m)/2+O(G).}                             \tag{2}
~~~

Every value has at most $|B|2^{-q\min(s,m)/2+O(G)}$ representations. In particular the same formula holds with the log support replaced by the min-entropy or collision entropy of $b_1+x^s b_2$. For $s\le n/4$ this matches the entire leading shift cost in (9) of the linked note using just two inputs. Beyond the length of $U$ the support is at least $p2^{-O(G)}$ while the two windows fit.

Indeed for any set $J$ inside an interval of length $2n$, the [selected-site estimate (1)](intervals-and-selected-powers-at-the-half-bit-bound.md#the-two-slopes) gives

~~~math
       \#\{u:S_J(u)\le a\}\le p2^{-q|J|/2+qa+O(E)}.                  \tag{3}
~~~

Every sum has $S_{U\cap(U-s)}\ll G/q$ by the sine addition formula. For one fiber subtract a fixed pair in it. The differences in the first entries determine the pairs, and belong to $(B-B)\cap x^s(B-B)$. Each has $S_{U\cup(U-s)}\ll G/q$. Apply (3) to the intersection of the windows for the support and to their union for the fibers. This proves both bounds by (1).

## Several simultaneous observations

Let $M$ be an integer $d\times r$ matrix of rank $d$ modulo $p$. For each $t$ in the union of the windows let $`I_t=\{i:t\in U_i\}`$, and let $M_{I_t^c}$ consist of the columns with indices outside $I_t$. Put

~~~math
       h_t=d-\mathop{\mathrm{rank}} M_{I_t^c},\qquad
       A=d\log_2 p-\frac q2\sum_t h_t .
~~~

For $Y=M(u_1,\ldots,u_r)^{\mathsf T}$ one has

~~~math
  \boxed{A-O_M(G)\le-\log_2\max_y\Pr(Y=y)
             \le\log_2|\mathop{\mathrm{supp}}Y|\le A+O_M(G).}           \tag{4}
~~~

In particular the answer accounts for dependencies among simultaneous observations of the same inputs. The point probabilities on the support are bounded above by $2^{O_M(G)}$ times the uniform probability there.

More precisely let $D$ be the maximum of one and the absolute values of all square minors of $M$. Each error in (4) is

~~~math
                 O\big(rG(1+r^2D^{4r+4}/L^2)\big)                    \tag{5}
~~~

with an absolute constant. For example matrices with every minor in $`\{0,1,-1\}`$ have error $O(rG)$ if $r\le L$. There is no need to choose $B$ again for different matrices.

### Counting triangular constraints

Use a uniform vector $v\in\mathbb F_p^a$. Suppose at each position $t$ in the common interval one has some linear forms

~~~math
         f_{tj}(v)=C v_j+\sum_{i\lt j}c_{tji}v_i ,
                      \qquad j\in P_t\subseteq\{1,\ldots,a\}
~~~

where $C\ne0$ is common to all forms. By the [phase removal inequality (4)](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#two-inputs-to-the-count),

~~~math
   \Pr\left\{\sum_t\sum_{j\in P_t}
                \sin^2(\pi x^t f_{tj}(v)/p)\le b\right\}
      \le 2^{-q\sum_t|P_t|/2+qb+O(aE)}.                              \tag{6}
~~~

Indeed take the exponential with coefficient $-z_0$ on the sum. Average first over $v_a$ with the other coordinates fixed. In its terms the earlier coordinates only shift the phases, so the expectation increases weakly on dropping those shifts. Use the permutation $v_a\mapsto C v_a$ and the selected-site estimate on the positions with $a\in P_t$. Repeat in decreasing order and apply Markov's inequality.

There are at most $2r+1$ patterns of $I_t$. In each of the two applications below the forms at a pattern first have a common pivot $C_t$, an integer nonzero modulo $p$ of magnitude at most $D$, chosen once per pattern. Multiply each pattern's forms by the product of the pivots at all other patterns to get the same $C$ in (6). Use pivot one for empty systems.

### Support

For each pattern scan the rows of $M_{I_t^c}$ from first to last, retaining rows that increase rank. Call the retained index set $R$. Choose columns $K\subseteq I_t^c$ giving a nonsingular square matrix $M_{R,K}$ with determinant $C_t$ (empty determinant one). Each skipped row $j$ is a combination of earlier retained rows on the inactive columns. After multiplication by $C_t$ its combination coefficients are integers given by minors, modulo $p$. Thus

~~~math
            C_t Y_j-\sum_{i\in R,\ i\lt j} c_{ji}Y_i
                       =\sum_{l\in I_t} a_{jl}u_l .
~~~

The coefficients on the right can be taken to be bordered minors of $M_{R,K}$ by determinant expansion, so $|a_{jl}|\le D$. There are $h_t$ such forms. After making the pivots common, all right hand coefficients are at most $D^{2r+2}$ in absolute value.

For each form the absolute sine of its phase is bounded by the sum of the corresponding absolute sines for $u_l$ times the absolute coefficients. Squaring by Cauchy–Schwarz, summing over at most $r$ forms per site and using $S_{U_l}(u_l)=S_U(b_l)$ gives a total at most

~~~math
                 b\ll r^3 D^{4r+4} G/(qL^2).
~~~

Apply (6) to uniform outputs in $a=d$ coordinates and multiply by $p^d$. This proves the upper bound on the support.

### Fibers

Subtract a fixed point in a nonempty fiber. The differences $w$ satisfy $Mw=0$ and $S_{U_i}(w_i)\ll G/(qL^2)$. Choose $d$ independent columns of $M$ once. The remaining $r-d$ coordinates of $w$ serve as free coordinates $v$ in a fixed order.

At each pattern stack under $M$ the coordinate rows $e_i^{\mathsf T}$ for $i\in I_t$. The stack has rank $`|I_t|+\mathop{\mathrm{rank}} M_{I_t^c}`$ by eliminating the active columns with the coordinate rows. Retain all rows of $M$ and enough coordinate rows to form a row basis. In this smaller matrix first take the $d$ fixed columns, then scan the free columns from last to first retaining columns increasing rank. This gives a nonsingular square submatrix of determinant $C_t$. Expansion along the coordinate rows shows $|C_t|\le D$.

Multiply the row system by the adjugate of this square matrix. Each selected free column $j$ now gives a form with pivot $C_t$ on $v_j$ and only earlier free coordinates besides it. Indeed any skipped free column was spanned by the columns retained before it in the scan. On the kernel, the form equals an integer combination of the retained active $w_i$. The coefficients are cofactors from deleting coordinate rows, so their absolute values are at most $D$ by the same expansion. There are $|I_t|-h_t$ selected free columns.

The preceding common pivot construction and sine bound apply unchanged to these forms. Hence each fiber has size at most

~~~math
        p^{r-d}2^{-q(rm-\sum_t h_t)/2+O(rG(1+r^2D^{4r+4}/L^2))},
~~~

since $\sum_t |I_t|=rm$. Divide by $|B|^r$ and use (1) to finish (4).

For instance observing $(u_1-u_2,u_2-u_3)$ costs $q/2$ bits of log support from the ambient size per position covered by exactly two windows and $q$ bits per position covered by all three. At a position covered by the first and third alone neither individual difference is constrained, but their sum is. This explains why the overlap of each individual observation's windows does not in general determine the joint count.

## The degree of a rational function on a stride

The two-input estimate also applies to arithmetic multipliers. Take nonzero integer polynomials $P,Q$ and let $d=\max(\deg P,\deg Q)\ge1$. Suppose their reductions are coprime modulo $p$ and at least one still has degree $d$. Take a positive integer stride $a$ with $ad\le m$. Write $`H=\max(\|P\|_1,\|Q\|_1)`$ for the larger sum of absolute coefficients. If

~~~math
                          (2d)^{3/2} H^{2d-1}\le L ,
~~~

then on the same $B$,

~~~math
    \boxed{\log_2 |P(x^a)B+Q(x^a)B|
                 =\log_2|B|+qad/2+O(G).}                              \tag{7}
~~~

The min-entropy satisfies the same formula with absolute constants. Thus when $Q(x^a)\ne0$ the shift cost of $P(x^a)/Q(x^a)$ agrees with that of $x^{ad}$. For two nonzero rational function values, scale out the second one and apply (7) to the reduced quotient when it meets the hypotheses.

The support upper bound follows from (3) on $[0,m-ad)$ by the sine addition formula and $H\le L$. For the other direction write $`P_*=P(x^a)`$ and $`Q_*=Q(x^a)`$. Differences in a single fiber are of the form $`(Q_*v,-P_*v)`$, since the two values cannot both vanish. Each of $`S_U(P_*v)`$ and $`S_U(Q_*v)`$ is $O(G/(qL^2))$.

Form the square matrix of the coefficient rows of $T^i P,T^i Q$ for $0\le i<d$ in degrees below $2d$. Its determinant $D_0$ is nonzero modulo $p$. Indeed a relation $AP+BQ=0$ with both multiplying polynomials of degree below $d$ is impossible by coprimality and the larger degree. The adjugate writes every $D_0 T^j$, $0\le j<2d$, as an integer linear combination of those rows. Every coefficient has magnitude at most $H^{2d-1}$ by Hadamard's inequality.

Let $J=[0,m-(d-1)a)$. For $t\in J$ all $t+ia$ with $0\le i<d$ lie in $U$. Using the adjugate at $x^a$ and the triangle inequality for the Euclidean norm of the sines on $J$ gives

~~~math
         S_{J+ja}(D_0 v)^{1/2}
             \ll 2dH^{2d-1}\sqrt{G/q}/L
                           \qquad(0\le j<2d).
~~~

Since $|J|\ge a$, these translates cover $[0,m+da)$. Summing the squared estimates gives $S_{[0,m+da)}(D_0 v)\ll G/q$ by the size condition. Apply (3) to $D_0 v$ to finish the fiber bound and (7).

### A polynomial with a gap before the leading term

For a single polynomial $F(T)=c T^s+W(T)$, $1\le s\le m$, $c\ne0$ modulo $p$, let $g=s-\deg W>0$ (take $g=s$ when $W=0$). Put $`h=\|F\|_1`$, $j=\lceil s/g\rceil$. Whenever $(j+1)h^j\le L$,

~~~math
       \log_2 |B+F(x)B|=\log_2|B|+qs/2+O(G).                         \tag{8}
~~~

Again the lower bound holds even for min-entropy. This condition allows long polynomials with a gap proportional to the degree.

Indeed the upper bound uses $[0,m-s)$ as before. A fiber difference gives $v,F(x)v$ with square roots of their phase sums on $U$ at most $A\ll\sqrt{G/q}/L$. For $0\le l\le j$ write

~~~math
         X_l=\sqrt{S_{[0,m+\min(lg,s))}(c^l v)} .
~~~

One has $X_0\le A$ and $X_l\le h X_{l-1}+|c|^{l-1}A$ for $l\ge1$. On the first $s$ sites use multiplication by $c$. On the rest subtract $s$ from the position and use $c x^s=F(x)-W(x)$. The positions after subtraction lie in $U$, and adding any exponent from $W$ remains inside the preceding interval because $\deg W\le s-g$. The triangle inequality gives the stated recurrence. Thus $X_j\le(j+1)h^j A$. Apply (3) on $[0,m+s)$ to $c^jv$, as required.

### A lower bound on the multiplicative order of a shifted power

For $P(T)=(1+T)^d$ and $Q=1$ it suffices that $16^d\le L$. Indeed the matrix above consists of the $d$ coordinate rows in degrees below $d$ and the $d$ shifted rows of $P$. On the higher degrees the shifted rows form a triangular matrix with diagonal one. Its inverse, up to reversing the indices or transposing, is the triangular convolution matrix for the first $d$ coefficients of $(1+T)^{-d}$. Their absolute sum is $\binom{2d-1}{d-1}\le4^d/2$. Thus each higher coordinate is a combination of the shifted rows with total absolute coefficient at most $4^d/2$, plus a combination of the lower coordinates of total absolute coefficient at most $8^d/2$. The lower coordinates themselves need no change of basis.

In the preceding proof this gives an upper bound $`O(d\,(8^d/L)^2 G/q)`$ on the total squared sines. For an absolute error it is enough to take $16^d\le L$. In particular if $a d\le m$, $16^d\le L$ and $qad$ exceeds a sufficiently large absolute multiple of $G$, then $1+x^a$ is nonzero and $(1+x^a)^d\ne1$. Indeed zero would give just $B$ as the sumset, and one gives $B+B$ of log size at most $\log_2|B|+O(G)$ by (1) and (3).

More generally if those conditions hold then the order of $1+x^a$ exceeds $d$. Otherwise there is a multiple $j$ of its order in $(d/2,d]$, by taking the largest multiple at most $d$. The same proof with this $j$ gives the contradiction on increasing the absolute constant. This is a bound for an arithmetic function of the original multiplier with no assumed order condition on either of them.

### Powers of a fixed rational function

There is also an exponential size condition for every fixed pair $P,Q$ as in (7). Put $C_0=2dH^{2d-1}$ and $C=4d C_0^2 H$. For $j\ge1$, $a d j\le m$ and $C^j\le L$ one has

~~~math
   \boxed{\log_2|P(x^a)^j B+Q(x^a)^j B|
            =\log_2 |B|+q a d j/2+O(G).}                               \tag{9}
~~~

Here applying (7) directly to the powered polynomials would give a larger size requirement. Instead use the original change of basis repeatedly. At every degree bound $N\ge2d-1$, each $D_0 T^i$ for $0\le i\le N$ can be written $P A+Q B_0$ with $\deg A,\deg B_0\le N-d$ and $`\|A\|_1+\|B_0\|_1\le C_0`$. This follows by multiplying a row identity at degree bound $2d-1$ by a suitable monomial with exponent at most $N-(2d-1)$.

Start at $N=2dj-1$ and use the identity $2j-1$ times, each time decreasing the degree bound by $d$ and expanding the residual polynomials term by term. The last application starts at bound $2d-1$. Each term now contains $2j-1$ factors from $P,Q$, hence at least $j$ copies of one of them. Collect these copies and absorb the other $j-1$ factors into the coefficients. This gives

~~~math
   D_0^{2j-1} T^i=P^j A_i+Q^j B_i,\qquad
   \deg A_i,\deg B_i\lt dj,\qquad
   \|A_i\|_1+\|B_i\|_1\le C_0^{2j-1}H^{j-1}
~~~

for $0\le i<2dj$. The proof of (7) now applies because $`\sqrt{2dj}\,C_0^{2j-1} H^{j-1}\le C^j`$. It also gives the min-entropy formula.

In particular let $P,Q$ be fixed coprime integer polynomials over $\mathbb Q$, with larger degree $d\ge1$. For all sufficiently large $p$ the hypotheses on degrees and coprimality hold by the nonzero determinant. For a sufficiently large constant $K=K(P,Q)$, at every integer stride

~~~math
                     K\Delta n\le a\le n/(4d)
~~~

both values are nonzero and $P(x^a)/Q(x^a)$ has multiplicative order greater than $\lfloor n/(4ad)\rfloor$. Indeed put $j=\lfloor n/(4ad)\rfloor$ so that $a d j>n/8$ and take $L=C^j$. Then $\Delta\ln(2+L)\ll_{P,Q}1/K$, so $G$ is an arbitrarily small fixed fraction of $k$ on choosing $K$ large. The same $B$ works in (9) for every integer power between $j/2$ and $j$. A zero value would give only $|B|$ sums. An order at most $j$ would give a power in this range with both values equal, hence at most $|B+B|$ sums. Both contradict (9) and (1), (3).

The estimates give the leading expansion along the available shifts. They are compatible with a vanishing $q$, so a uniform gap is still required.
