# The shortest common binary word for independent copies of the full sumset

## A result at the original prime

Put $n=2^j$. Among $n$-bit primes $p$ and multipliers $x$ of order at least $n$ let $s_j$ be the minimum of

~~~math
     s=\frac{\ln|A|}{n},\qquad A=A_n(x),\qquad
     A_m(z)=\sum_{t=0}^{m-1}\{0,z^t\}.
~~~

Use [the retained indices](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#a-question-with-integer-comparisons), meaning $u^3s_u\ge j^3s_j$ for $j<u\le 2j$. Take **any exact minimum** there. Suppose $s=s_j\to0$. Failure of uniform exponential growth supplies such a sequence by the [retained length argument](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md). All the sets below are in the original field at this same $x$.

Set $K=\lfloor 10^{-4}/\sqrt s\rfloor$. For a word $b$ of $m$ bits put

~~~math
       Y_i(b)=\sum_{t\lt m}b_t x^{it}\qquad(1\le i\le K).
~~~

For nonempty $`I\subseteq\{1,\ldots,K\}`$ and integers $L_i\ge1$ define $`m_*(I,L)`$ to be the least $m$ for which the joint image of the $Y_i$ contains

~~~math
                 y+\prod_{i=1}^K B_i,\qquad
        B_i=\begin{cases}
                 c_i (L_i A) & i\in I,
                 \\ \{0\} & i\notin I .
             \end{cases}                                             \tag{1}
~~~

Here $L A$ is the sum of $L$ copies of $A$, equivalently the digit set $0,\ldots,L$ at every original position. The nonzero field scalars $c_i$ and the center $y$ must work for **every** tuple. Use infinity if there is no such word length.

**Theorem.** For all sufficiently late inputs there is one set $G\subseteq [K/4,K]\cap\mathbb Z$, $|G|\ge K/4$, such that for **every** nonempty $I\subseteq G$,

~~~math
   \boxed{\displaystyle
       m_*(I,\mathbf1)=(1+o(1))\frac{n}{\min I}.}                     \tag{2}
~~~

In particular a word of $O(n\sqrt s)$ bits can produce independent translated and scaled copies of the **whole** original sumset in $\gg 1/\sqrt s$ coordinates. The ordinary reading at $x$ is fixed throughout, as are all unselected readings through $K$. The elementary lower bound $m\ge n/\min I$ holds at any input with $|A|<p$. Indeed $Y_i$ takes values in $A_{im}(x)$, and the ordinary sets grow strictly before filling the field, since a nonempty proper set cannot be invariant by a nonzero translation.

More generally, for each fixed $B\ge1$, uniformly over these $I$ and all digit caps with $\ln|L_i A|\le B\ln|A|$,

~~~math
        \boxed{\displaystyle
           m_*(I,L)=(1+o(1))\max_{i\in I}
                             \frac{\ln |L_i A|}{i s}.}                \tag{3}
~~~

Thus even the simultaneous problem has the leading cost of the most demanding single coordinate. The [earlier product bound](../2026-12-24/independent-binary-readings-at-many-powers-of-one-multiplier.md#a-cartesian-product-inside-the-joint-image) gave sets of large log size. Here the target sets themselves are prescribed, the word is shorter and the length has a matching lower bound. The [deletion theorem](changing-one-power-sum-at-a-time-after-deleting-binary-words.md#a-question-about-consecutive-powers-in-one-prime-field) concerns a different conclusion after arbitrary restrictions on the words. We use all words for (1).

## Lifting and the number of targets

Use the [retained estimates (3)](../2026-12-24/independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors) and [degree preservation at exact minima](../2026-12-24/independent-binary-readings-at-many-powers-of-one-multiplier.md#the-entire-initial-interval-at-exact-minima). There is a nontorsion unit $\alpha$ reducing to $x$ with degree $d$, log Mahler measure $H$ and

~~~math
       S=\ln|A|,\qquad H\sim s,\qquad d\ln n=o(S).
~~~

Write $P_i$ for the minimal polynomial of $\alpha^i$ and $h_i=\ln M(P_i)$. For at least $5K/8$ indices through $K$ the degree remains $d$, and then $h_i=iH$. In general $h_i\le iH$ and the polynomials are pairwise distinct, since log measure divided by degree is $iH/d$.

For all caps in (3) we have

~~~math
                \ln |L A|=nH+d\ln L+O(d\ln(2n)).                     \tag{4}
~~~

First suppose $d\ln L\le (B+2)S$. A nonzero difference of readings at $\alpha$ has absolute integer norm at most $(nL)^d e^{nH}<p$. So the count is exact in the number field. The [embedding bound (6)](changing-one-power-sum-at-a-time-after-deleting-binary-words.md#returning-to-one-prime-and-retaining-all-words) with digits through $L$ gives the upper bound $nH+d\ln(2nL+1)$.

For the lower bound the binary set in real power coordinates spans dimension $d$, as it contains zero and the power basis. Triangulate its convex hull using all its points as vertices. Such a triangulation follows by successive subdivision at unused points. There are at least $|A|-d$ maximal simplices since the facet adjacency graph is connected and each new simplex in a connected ordering adds at most one vertex. In each simplex take all sums of its $d+1$ vertices with positive integer multiplicities totaling $L$. After division by $L$ these are distinct interior points, so for $L\ge 2d$ the count is at least $(|A|-d)\binom{L-1}{d}$. Here $S\ge nH$ by the [binary support bound (2)](../2026-12-22/one-alphabet-for-all-finite-lists-of-simultaneous-readings.md#the-cost-of-the-union-of-the-roots). Smaller $L$ only require $|LA|\ge |A|$. This proves (4) in the stated preliminary range. At $L=\lfloor\exp((B+2)S/d)\rfloor$ the lower bound exceeds $BS$ in logarithms. Monotonicity therefore covers every cap in (3).

For the lower bound on $`m_*`$ it suffices to consider $m\le 10B n/K$ for $I\subseteq[K/4,K]$. Projection onto coordinate $i$ in (1) and the same embedding bound at $\alpha^i$ give

~~~math
                  \ln|L_i A|\le m iH+d\ln(2m+1).
~~~

The error is $o(S)$, giving the required lower bound.

## The determinant cost averaged over the powers

Write $P=\prod_{i=1}^K P_i$, $r=\deg P$, $h_R=\ln M(R)$ for any monic integral $R$ with unit constant coefficient, and $D_R=\deg R$. Thus $r\asymp Kd$ and $h_P\le K(K+1)H/2<10^{-6}$. Let $T_R(w)$ be the lattice of integer multiples of $R$ of degree below $w$ with the Euclidean coefficient norm. Put

~~~math
      t_R(w)=\ln\det T_R(w),\qquad
      E_R(v)=t_R(v+D_R)-v h_R,\qquad E_R(0)=0.
~~~

These excesses are nonnegative, increasing weakly and concave in $v$, by Jensen and Parseval on each successive monic orthogonal residual and by shifting the previous trial. Use $\lambda=10^{-5}$ and

~~~math
            M=\lceil C_0 Kd\ln(2Kd)\rceil
~~~

for a sufficiently large absolute constant $C_0$. We detail the inputs to the [short multiplier construction (5)–(7)](../2026-12-23/a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices) because here $P$ has many factors.

For $M\le w\le 2M+1$ the squarefree Vandermonde estimate gives $E_P(w-r)\le rh_P+(r/2)\ln w$. The same bound holds with the respective degree and measure for every subproduct. Minimize $`\ln\det U+\lambda(w-\mathop{\mathrm{rank}}U)`$ over sublattices of $T_P(w)$, taking greatest rank in a tie. By (5) of that construction the codimension is at most $r+O(r\ln(2M)/(\lambda-h_P))$. This is as small a fraction of $M$ as needed on taking $C_0$ large. At two consecutive widths with equal codimension we obtain $M\le w<2M$, a monic multiple $Q=P A_0$ with unit constant coefficient and degree $D$ equal to that codimension, and $v=w-D$, with

~~~math
       h_Q\le\lambda,\qquad
       E_Q(v)+v h_{A_0}+(\lambda-h_P)(D-r)\le E_P(w-r).               \tag{5}
~~~

The minimizing lattices at $w,w+1$ are the full fitting multiples of $Q$. This argument uses only divisibility by the monic $P$ and the excess bound. We do not need $A_0$ coprime to $P$.

For $m\ge C_1 w$ the [binary covering argument (2)–(3) and (7)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) gives a center $y_m$ modulo $Q$ with

~~~math
 y_m+\left(\mathbb Z[X]/(Q)\ \cap\ V_m[-0.01,0.01]^m\right)
                         \subseteq V_m\{0,1\}^m,                      \tag{6}
~~~

where $V_m$ is reduction into the power basis modulo $Q$ over the reals. Indeed minimality gives the initial dual determinant bound by testing the kernel of a primitive dual sublattice. The determinant increment at $w$ is at most $\lambda$ by padding with a zero, and all subsequent increments are no larger by concavity. These are exactly the two inputs to that argument.

For $`J\subseteq\{1,\ldots,K\}`$ put $P_J=\prod_{i\in J}P_i$. Uniformly,

~~~math
                      E_{Q/P_J}(v)\ll r\ln(2M).                     \tag{7}
~~~

To check this use the [capped variational estimates (2)–(3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) at width $v$, taking $C_0$ large enough that $v$ exceeds the required absolute multiple of $D$. In that notation $L_Q,L_{P_J}\ll r\ln(2M)$ by (5) and the subproduct bound, since $D\ll r\ln(2M)$ by (5). For $R=Q/P_J$ use $f_R=f_Q-f_{P_J}$ and test at the maximizing density for $R$. Then

~~~math
 E_R(v)\le L_R\le 2\sqrt{L_R}(\sqrt{L_Q}+\sqrt{L_{P_J}})
                      +3(L_Q+L_{P_J}).
~~~

Absorption gives (7), also immediate if $R=1$.

The key point is to charge (7) **once for an entire set of indices**. For $v$ points on the circle use probability measure proportional to squared Vandermonde times normalized angular measure. Expansion of the two determinants and integration give

~~~math
          e^{2E_R(v)}=\mathbb E\prod_{a=1}^{v}
                                 |R(z_a)e^{-h_R}|^2 .
~~~

In fact the integral before dividing out the measure term is the Gram determinant of the first $v$ shifts. Use $(Q/P_J)\prod_{i\in J}(QP_i)=Q^{|J|+1}$ and Hölder with equal exponents. It follows that

~~~math
           \sum_{i\in J}(E_{QP_i}(v)-E_Q(v))
                   \ge E_Q(v)-E_{Q/P_J}(v).
~~~

Restrict $J$ to indices preserving degree. For $\Delta_i=t_{QP_i}(w)-t_Q(w)$, use $E_{QP_i}(v-d)\ge(1-d/v)E_{QP_i}(v)$ to obtain

~~~math
                \sum_{i\in J}(v iH-\Delta_i)\ll Kd\ln(2M).          \tag{8}
~~~

Indeed the additional costs are at most $\sum_{i\in J}d(h_Q+h_i)+|J|(d/v)E_Q(v)$. All implied constants above are independent of $C_0$ once sufficiently large.

## Exact interpolation with the remaining powers fixed

There are at least $3K/8$ degree-preserving indices in $[K/4,K]$. On this range $iH\gg 1/K$ since $K^2H\to10^{-8}$. Remove those for which $P_i\mid A_0$ or $\Delta_i<v iH/2$. By (5) the first loss is at most $O(Kr\ln(2M)/v)$. Applying (8) just to the second bad set gives the same bound. Thus the total number lost is $O(K(1+\ln C_0)/C_0)$, leaving $|G|\ge K/4$ on fixing $C_0$ large enough.

For each $i\in G$ put $\beta_i=\alpha^i$. Project $T_Q(w)$ off the real span of $T_{QP_i}(w)$. The resulting rank-$`d`$ lattice has determinant $e^{-\Delta_i}$ by primitivity and the quotient formula for covolumes. Minkowski gives a nonzero real polynomial $F_i$ in this lattice with

~~~math
       \|F_i\|_2\le 2\sqrt d\,e^{-\Delta_i/d},\qquad
       F_i=Q(B_i^0+P_i B_i^1),
~~~

where $B_i^0$ is integral and $B_i^1$ real. In this formula the superscripts denote polynomials, distinct from the sets in (1). We have $P_i\nmid B_i^0$ since otherwise the projection is zero. Thus $`c_i^*=F_i'(\beta_i)=Q'(\beta_i) B_i^0(\beta_i)\ne0`$.

For $0\le a<i$ use the [residue interpolation formula (8)–(10)](../2026-12-24/one-scalar-for-every-length-with-nearly-linear-padding.md#interpolating-all-residues-in-the-same-lattice) over all embeddings of $\mathbb Q(\alpha)$,

~~~math
             U_{i,a}(X)=\sum_\sigma (\sigma\alpha)^a
                                 \frac{F_i(X)}{X-\sigma\beta_i}.
~~~

Replacing $F_i$ by $P_i$ in the sum gives an integral polynomial by trace. Multiplying this integral polynomial by $(Q/P_i) B_i^0$ therefore gives $U_{i,a}$ modulo $Q$. In particular $U_{i,a}$ represents an integral class, $Q\mid P_i U_{i,a}$ over the reals, and

~~~math
       U_{i,a}(\alpha^l)=
          \begin{cases}
             c_i^*\alpha^a & l=i,
             \\ 0 & 1\le l\le K,\ l\ne i.
          \end{cases}
~~~

Each coefficient after division by $X-z$ at a root of $F_i$ is at most $`\|F_i\|_1`$ in modulus, by division from the appropriate end according as $|z|\le1$ or $|z|>1$. Consequently,

~~~math
       \sum_{i\in G}\sum_{a\lt i}\|U_{i,a}\|_1
         \le K^2d e^{KH} w^{3/2}\max_{i\in G}\|F_i\|_2\le0.01 .        \tag{9}
~~~

Here $\Delta_i/d\gg C_0\ln(2Kd)$, so one absolute choice of $C_0$ works.

For each requested $i\in I$ take

~~~math
       \ell_i=\lceil n/i\rceil,\qquad
       u_i=\left\lceil\frac{d\ln(4d L_i)}{iH}\right\rceil.
~~~

In the power basis at $\beta_i$, the columns given by $1,\ldots,\beta_i^{d-1}$ and their multiples by $\beta_i^{u_i}$ have some $d$-column minor of absolute value at least $2^{-d}e^{u_i iH}$. Indeed the matrix of multiplication by $\beta_i^{u_i}$ has an exterior power of this spectral radius before the factor $2^{-d}$, taking the number of expanding conjugates as the order. Bound by the maximum absolute row sum and complete the resulting minor with identity columns.

The parallelepiped on the selected columns with coefficients in $[-1/(2dL_i),1/(2dL_i)]$ has volume at least $2^d$. Some translate contains two distinct integer points by averaging. Subtract them to obtain a nonzero $v_i\in\mathbb Z[\beta_i]$ with a real representative $R_i$ of degree below $u_i+d$ and coefficient one-norm at most $1/L_i$. The product $R_i U_{i,a}$ is still integral modulo $Q$, since $Q\mid P_i U_{i,a}$.

Prescribe arbitrary digits $0\le b_{i,t}\le L_i$ for $t<n$, padding by zeros up to $i\ell_i$. Form

~~~math
     \sum_{i\in I}\sum_{a\lt i} R_i U_{i,a}
                         \sum_{k<\ell_i} b_{i,ik+a} X^k .
~~~

This represents an integral class, its coefficients have absolute value at most $0.01$ by (9), and it fits in every width

~~~math
            m\ge C_1 w+w+d+\max_{i\in I}(\ell_i+u_i).
~~~

Apply (6). Evaluation of the resulting single binary word at all $\alpha^l$ realizes (1) in the field of $\alpha$, with scalars $`v_i c_i^*`$ and every unselected coordinate fixed. At the least integer width displayed above, (4) gives

~~~math
  m=\max_{i\in I}\frac{\ln |L_i A|}{iH}
                       +O(Kd\ln n)
      =(1+o(1))\max_{i\in I}\frac{\ln |L_i A|}{i s}.                 \tag{10}
~~~

Indeed $K^2 d\ln n=o(n)$ and $\ln(2Kd)=O(\ln n)$. The change from $H$ to $s$ in the last expression uses $H\sim s$.

Each scalar is itself a difference of two binary readings at $\alpha^i$ by using the zero input and a singleton. Hence it belongs to $\mathbb Z[\alpha]$ and its absolute norm is at most $m^d e^{miH}<p$, since $m=O_B(n/K)$ and $S=o(n)$. It remains nonzero at the given reduction. This proves (3), and (2) follows at $L_i=1$.

## A fixed number of consecutive powers with one common scalar

There is a simpler test with **all** the indicated coordinates and only one difference of powers. In this section $n=\lceil\log_2 p\rceil$ is unrestricted and $Y_i(b)=\sum_{t<m} b_t x^{it}$ for $1\le i\le 2k$. Fix an integer $k\ge2$, let $m=\lceil n/k\rceil$, and take $x$ of order at least $n$.

Ask if there are $0\le a<n$, $1\le q<n$ and a single $m$-bit word $b^0$ such that for **every** $k$-tuple $z\in A_n(x)^k$ there is an $m$-bit word $b$ satisfying

~~~math
      Y_i(b)-Y_i(b^0)=
       \begin{cases}
          0 & 1\le i\le k,
          \\ x^a(1-x^q) z_{i-k} & k\lt i\le 2k .
       \end{cases}                                                   \tag{11}
~~~

**Theorem.** Any success forces
$\ln |A_n(x)|/n\le (1/k^2+1/(kn))\ln2$.
Conversely, there is an absolute $c>0$ such that a rate below $c/k^2$ at even one sufficiently large eligible input implies success at arbitrarily large primes. In this direction $a,q$ can be chosen before the new primes. Thus uniform exponential growth is equivalent to ruling out (11) at all sufficiently large primes for **one** $k$. This exclusion is open.

The upper bound follows from $|A_n(x)|^k\le 2^m$ since the scalar is nonzero. For the converse, use [the lift and least-degree choice](changing-one-power-sum-at-a-time-after-deleting-binary-words.md#choosing-the-size-of-the-measure), with $10^{-8}$ in place of $1/256$ and $2k$ in place of $K$. For sufficiently small absolute $c$ it gives a nontorsion unit $\alpha$ of degree $d$ with all powers of degree $d$ and

~~~math
                 10^{-8}\le (2k)^2 H\le 2\cdot10^{-8}.
~~~

Take $K=2k$ in the determinant construction. Only $K^2H$ in this fixed range and the degree conditions are needed there. Now $k,d$ are fixed, so increase $C_0$ until the upper bound for the number lost is strictly less than one. All $i=k+1,\ldots,2k$ have polynomials $U_{i,a'}$ satisfying (9) and nonzero scalars $`c_i^*`$.

We adapt the [difference of powers construction](../2026-12-22/one-difference-represents-every-word-on-a-short-progression.md#a-simultaneous-integer-statement) to independent targets. Inside $O=\mathbb Z[\alpha]$, every $`c_i^*\mathbb Z[\beta_i]`$ is a full rank additive subgroup. Choose $N\ge2$ such that $NO$ is contained in all of them. We can require $q$ to be a multiple of the order of $\alpha$ in the units modulo $NO$, and at the same time make $1-(\sigma\alpha)^q$ arbitrarily small at every neutral embedding $|\sigma\alpha|=1$. Indeed two nonnegative multiples of that order have simultaneous powers as close as desired in the finite product of circles. Take their positive difference. Then choose $a$ large to make $(\sigma\alpha)^a$ small at the contracting embeddings. Thus

~~~math
       g=\alpha^a(1-\alpha^q),\qquad
       v_i=g/c_i^*\in\mathbb Z[\beta_i]
~~~

give simultaneously arbitrarily small values of $v_i$ at the nonexpanding embeddings.

Each $v_i$ can therefore be made to have a fixed real representative $R_i$ of coefficient one-norm at most one. To see this, interpolate at the distinct conjugates of $\beta_i$. First interpolate $\sigma v_i$ on nonexpanding roots and zero on expanding roots by a polynomial of degree below $d$. Its norm is at most $1/2$ by choosing the preceding smallness sufficiently strong in the finitely many fixed Vandermonde systems. Then interpolate zero on nonexpanding roots and $(\sigma v_i)(\sigma\beta_i)^{-u}$ on expanding roots. For sufficiently large $u$ this also has norm at most $1/2$. Multiply this second polynomial by $X^u$ and add. Conjugation symmetry gives real coefficients.

Use these fixed $R_i$ in the interpolation after (9) with ordinary bits and $\ell_i=\lceil n/i\rceil$. The required width is at most $n/(k+1)+O_{\alpha,k}(1)$, hence at most $m$ eventually. Apply (6) at $m$, taking $b^0$ to represent the center. This gives (11) over the number field. Reduce at arbitrarily large primes admitting a root of the minimal polynomial of $\alpha$, as in the [prime reduction argument](changing-one-power-sum-at-a-time-after-deleting-binary-words.md#returning-to-one-prime-and-retaining-all-words). For large such primes $2^d e^{nH}<p$ ensures the required order by the norm test on $\alpha^t-1$ for $1\le t\le n$. The fixed $a,q$ are now below $n$. All the simultaneous identities survive, proving the assertion.

In fact the construction works with $`m=\lceil n/(k+1)\rceil+b_*`$ for a fixed nonnegative integer $`b_*`$ depending on the chosen unit and $k$. Thus in the converse it suffices to allow a bounded number of sites beyond the width suggested by the slowest of the requested powers.

## An arithmetic restriction on a short representation

The tighter length in the last proof matters. Here is an obstruction at that length, independent of the construction. Use (11) with $`m=\lceil n/(k+1)\rceil+b_*`$ for **fixed** integers $`k,b_*`$, $`b_*\ge0`$. The scalar parameters $a,q$ can vary with the input. Put

~~~math
      r=k+1,\qquad M_k=\mathop{\mathrm{lcm}}(1,2,\ldots,2k).
~~~

For every $k$ above an absolute threshold and then all sufficiently large $n$, success gives a nontorsion unit $\gamma$ reducing to $x$ of degree $d$ and log measure $H$, with

~~~math
 \begin{aligned}
           H&\le \frac{m\ln 2}{kn},&
           \gamma^q-1&\in M_k\mathbb Z[\gamma],
           \\ qH&\ge d\ln(M_k/2),&
           r(b_*+1)H&\ge d\big(\ln(r M_k)-o(1)\big).
 \end{aligned}                                                       \tag{12}
~~~

In particular $q\gg d k^3$ and $`b_*+1\gg d k^2`$ with absolute constants. For the size of $M_k$, even the bound $M_k\ge\binom{2k}{k}\ge 4^k/(2k+1)$ suffices. The valuation at a prime $\ell$ of the binomial coefficient is a sum of at most $\lfloor\log_\ell(2k)\rfloor$ terms in $`\{0,1\}`$ by the factorial formula.

Write $A=A_n(x)$ and $V=A_{\lfloor n/r\rfloor}(x^r)$. We have $V+xV\subseteq A$, and a translate of a nonzero multiple of $A$ lies in at most $`2^{b_*+1}`$ translates of $V$ by the $r$ coordinate. In particular $`|A|\le 2^{b_*+1}|V|`$. The triangle inequality for difference sets with intermediate set $-xV$ gives $|V-V|\le |A|^2/|V|$. Indeed each difference admits $|V|$ pairs of elements of $V+xV$ by adding a common element of $xV$ to one fixed representation. Since $-V$ is a translate of $V$, we get

~~~math
                 |A+A|\le 2^{2(b_*+1)}|V+V|
                           \le 2^{4(b_*+1)}|A| .
~~~

Counting tuples gives $s\le m\ln 2/(kn)$. By the [doubling lower bound (1)–(2)](../2026-12-24/a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#the-slope-of-the-digit-counts), for sufficiently large $k$ there is a nontorsion lift $\gamma$ with $H\le s$ and $`d\le 8(b_*+1)`$. Indeed the first alternative in the minimum gives an increase of at least $d(\ln 2)/2$, and the other is above the displayed upper bound for large $n$. A polynomial of degree at most $3n$ and coefficients bounded by four therefore has the same vanishing test at $x$ and at $\gamma$. A nonzero evaluation at $\gamma$ has log absolute norm at most $d\ln(12n+4)+3nH<\ln p$.

Take any $k<i\le 2k$. Request a single nonzero target $1$ at $i$. The difference word is an integral polynomial $F$ of degree less than $m$ with

~~~math
     F(\gamma^i)=g=\gamma^a(1-\gamma^q),\qquad
     F(\gamma^j)=0\qquad(1\le j\le 2k,\ j\ne i).
~~~

For a prime power $\ell^e\le2k$ choose $i$ in this range divisible by $\ell^e$. Such an $i$ exists by taking the power itself if greater than $k$, or the first multiple greater than $k$ otherwise. For $1\le t\le e$ let $R_t$ be the minimal polynomial of $\gamma^{i/\ell^t}$. These are distinct by their different logarithmic heights. Their product divides $F$ integrally. Each factor satisfies

~~~math
          R_t(\gamma^i)\equiv
            R_t(\gamma^{i/\ell^t})^{\ell^t}=0
                          \pmod{\ell\mathbb Z[\gamma]} .
~~~

Thus $\ell^e$ divides the **same** $g$ for every such prime power, though $F$ and $i$ can change. This proves the divisibility in (12) since $\gamma$ is a unit. Taking norms gives $M_k^d\le |N(g)|\le 2^d e^{qH}$.

Finally all the target words at coordinate $r$ lift by the same norm test. The coefficients in the tested polynomial are bounded by three and its degree is at most $3n$. Thus a translate of $g A_{r l}(\gamma)$ lies in $A_m(\gamma^r)$ with $l=\lfloor n/r\rfloor$. At each embedding put $R=|\sigma\gamma|$. Taking widths of convex hulls and integrating over planar directions gives

~~~math
  |\sigma g|\sum_{t\lt rl}R^t\le\sum_{t\lt m}R^{rt},
   \qquad
  |\sigma g|\le
       \frac{m}{l}\frac{\max(1,R)^{r(m-l)}}{\sum_{t\lt r}R^t}.
~~~

Indeed the integrated width of a sum of segments is proportional to the sum of their lengths. The second inequality follows by comparing the means of the two geometric lists, reversing both when $R>1$. The product of the denominators is at least $r^d$ by arithmetic and geometric means and the unit norm. Since $m/l=1+o(1)$ and $`m-l\le b_*+1`$, multiplication proves (12).

This rules out small shifts and small padding. Both are allowed to depend on the fixed unit in the construction, so the restriction still leaves the general case open.
