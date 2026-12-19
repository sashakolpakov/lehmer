# Simultaneous signed ratios at the first doublings

One pair of signed words can realize prescribed rational ratios at many selected multipliers at once. We count the distinct joint values, including when some coordinates are required to vanish. As the width grows, each free coordinate contributes a positive part with its own threshold.

For the ratio $2^{h^3}$ at the last index, the first width at which **all** coordinates can be nonzero has relative error $O(h^{-2})$. This estimate allows different ratios at earlier indices. It gives a polynomial upper bound for a product of the first widths after normalization. A bound independent of the endpoint would prove uniform exponential growth.

## Data and range

Use the [selection and first doubling rule](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test). Thus $n_i=2^i$, the prime $p_i$ has $n_i^2$ bits, and $x_i$ is a selected multiplier. Write $d_i$ for its selected relation length, $Y_v(x)$ for the number of binary sums of the first $v$ powers starting with one, and

~~~math
       t_i=2\ln(2n_i),\qquad
       f_i=\frac{\ln Y_{n_i}(x_i)+t_i d_i}{n_i},\qquad
       u_i=\frac{t_i d_i}{n_i f_i}.
~~~

The set $K$ retains the first index where the selected degree has at least doubled since the previous retention. Use a sufficiently large $h\in K$, and put

~~~math
       n=2^h,\qquad W=n h^8,\qquad \Lambda=h^3\ln 2 .
~~~

Take a nonempty list $A$ of distinct pairs $\ell=(i,q)$ satisfying

~~~math
 \begin{gathered}
     i\in K,\qquad h/2+5\log_2 h\le i\le h,\qquad q\in\mathbb Z_{\ge1},
        \qquad \sum_{\ell=(i,q)\in A} q f_i\le (\ln 2)/500 .
 \end{gathered}                                                       \tag{1}
~~~

At each pair set $z_\ell=x_i^q$ in the field modulo $p_i$. Prescribe a nonzero rational $a_\ell/e_\ell$ in lowest terms with $e_\ell>0$. The allowed height depends on the index,

~~~math
      M_\ell=\max(|a_\ell|,e_\ell),\qquad
      d_i\ln M_\ell\le d_h\Lambda .
~~~

All these conditions can be tested by integer arithmetic. In particular $n_i$ divides $n$ in the sum in (1).

Write $\alpha_i$ for a [minimizing lift](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) of degree $d_i$ and $H_i=\ln M(\alpha_i)$ for its log Mahler measure. For $\ell=(i,q)$ put $g_\ell=qH_i$, and let $D=\sum_{\ell=(i,q)\in A}d_i$.

## Counting simultaneous values

A signed word of width $b$ is a polynomial of degree below $b$ with coefficients in $`\{-1,0,1\}`$, allowing zero. For $B\subseteq A$ let $C_B(b)$ be the set of vectors $y$ given by **one** pair $U,V$ of signed words of width $b$ such that

~~~math
       y_\ell=e_\ell U(z_\ell)=a_\ell V(z_\ell)
                     \quad(\ell\in A),\qquad y_\ell=0\quad(\ell\in B).
~~~

Put

~~~math
      m_\ell=b g_\ell-d_i\ln M_\ell,\qquad
      L_B=\sum_{\ell\in A\setminus B}(m_\ell)_+,\qquad
      E=D\ln(5b).
~~~

**Theorem 1.** For all $1\le b\le W$, simultaneously in the list, the ratios and the zero constraints,

~~~math
       \boxed{\displaystyle
             L_B-2E\le \ln |C_B(b)|\le L_B+E .}                       \tag{2}
~~~

For $\ell\notin B$, if $m_\ell<-d_i\ln b$ then that coordinate must also be zero. If a nonempty subset $P\subseteq A\setminus B$ satisfies

~~~math
           \min_{\ell\in P} m_\ell\ge 3E+\ln(2|P|),                    \tag{3}
~~~

one can require **every** coordinate in $P$ to be nonzero and keep the lower bound in (2) with just an additional loss $\ln 2$.

### Transfer to the chosen algebraic units

By [the binary lower bound (6)](the-first-signed-ratio-equal-to-the-width.md#lifting-and-a-norm-bound-for-a-short-reading), $0.54 H_i\le f_i$. Thus $\sigma=\sum_{\ell\in A}g_\ell\le 1/100$. The [small-measure support bound (8)](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) and the [upper volume estimate (2)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) now give

~~~math
         H_i+\frac{t_i d_i}{n_i}\le f_i
                   \le H_i+\frac{3t_i d_i}{2n_i}.                     \tag{4}
~~~

Consequently [the disjoint powers argument and joint binary lower bound](disjoint-powers-and-a-joint-count-at-all-the-retained-widths.md) apply here. Although that note assumes a zero limiting rate, its proof needs only (4) at the indices used, the exact native minimum there, and $\sigma\le 1/100$. Indeed a drop in degree under powering would give a conjugacy class product of degree at most $d_i/2$ with the same measure, contradicting (4) by the upper volume estimate at $n_i$. The powered degrees are therefore $d_i$, and the measures in logarithms are $g_\ell$. Testing the earlier lift at the later index gives, for any two sufficiently late kept $i<j$ with $f_j\le(\ln 2)/500$,

~~~math
         H_i-H_j\ge\frac{t_j(d_j-3d_i/2)}{n_j}
                    \ge\frac{t_jd_j}{4n_j}.                          \tag{5}
~~~

The powered conjugate sets are disjoint by degree at different indices and by measure at the same index. Applying the binary volume lower bound in the disjoint powers argument, the set of joint readings of one binary word of width $b$ has size at least $\exp(b\sigma)$.

All equalities needed for (2) transfer exactly between native and finite readings. In fact $n_i^2\ge n h^{10}$. A nonzero value at $\alpha_i^q$ of a polynomial of width $b$ with coefficient magnitudes at most $4M_\ell$ has log absolute norm at most

~~~math
       d_i\ln(4b)+d_h\Lambda+b g_\ell
                    \le O(nh^3)+W/100\lt \ln p_i .
~~~

Such a value cannot vanish at $z_\ell$. Native equalities always reduce. This also shows $a_\ell,e_\ell$ are invertible at their coordinates. In particular the transfer holds for differences of the expressions $e_\ell U-a_\ell V$, and for each word separately.

### Packing and a common fiber

For an algebraic integer in the field of $\alpha_i$, suppose the absolute values of the embeddings are bounded by

~~~math
                R\max(1,|\tau(\alpha_i^q)|)^{b-1}
                     \quad\text{at each embedding }\tau .
~~~

There are at most $(1+2R\exp((b-1)g_\ell/d_i))^{d_i}$ such integers. Divide each coordinate by its displayed factor after $R$. Distinct points in this scaled space have maximum distance at least $\exp(-(b-1)g_\ell/d_i)$ by the nonzero integral norm of their difference. Pack disjoint open balls of half that radius, taking one real line per real embedding and one complex plane per pair, in total real dimension $d_i$.

For a vector in $C_B(b)$, coprimality gives

~~~math
        U(\alpha_i^q)=a_\ell w,\qquad V(\alpha_i^q)=e_\ell w
~~~

with $w$ an algebraic integer by Bézout's identity. Pack with $R=b/M_\ell$. The log count at this coordinate is at most

~~~math
       d_i\ln(1+2b\exp(m_\ell/d_i))
                        \le (m_\ell)_+ + d_i\ln(3b).
~~~

This proves the upper bound. If $m_\ell<-d_i\ln b$, the absolute norm of $w$ is below one, proving the forced zero assertion.

For the lower bound take $`J=\{\ell\notin B:m_\ell>0\}`$. Among all distinct joint binary readings fix the coordinates outside $J$ to values giving a largest fiber $\mathcal U$. Write $D_J=\sum_{\ell=(i,q)\in J}d_i$. Packing the fixed coordinates with $R=b$ before fixing them gives

~~~math
       \ln|\mathcal U|\ge b\sum_{\ell\in J}g_\ell
                                  -(D-D_J)\ln(3b).
~~~

On $\mathcal U^2$ take the map

~~~math
           (u,v)\longmapsto
                   (e_\ell u_\ell-a_\ell v_\ell)_{\ell\in J}.
~~~

Packing with $R=2b M_\ell$ bounds the log image size by

~~~math
             \sum_{\ell=(i,q)\in J}(b g_\ell+d_i\ln M_\ell)
                            +D_J\ln(5b).
~~~

A largest fiber thus has log size at least $L_B-2E$. Fix a pair in that fiber and subtract its two binary representatives from the two representatives of each pair in the fiber. This gives common signed words $U,V$, zero in value on all coordinates outside $J$. The vectors $y$ obtained are distinct, since they determine both differences of joint readings by invertibility. This proves (2), including the case of empty $J$.

Finally, the vectors with a specified $\ell\in P$ zero are counted by $`C_{B\cup\{\ell\}}(b)`$. Under (3) their total over $\ell\in P$ is at most $\exp(L_B-2E)/2$ by the upper estimate. Removing them gives the asserted simultaneous nonvanishing.

## The transition in width

Now use at most one pair per index, require $(h,1)\in A\setminus B$, and choose $M_{(h,1)}=2^{h^3}$. All other ratios and zero constraints remain arbitrary within the stated range. Thus $D<2d_h$ by doubling. Let $r_h$ be the first width at which a vector in $C_B(b)$ is nonzero in **every** coordinate outside $B$. For a finite procedure use $W$ if none occurs through $W$.

**Theorem 2.** For all sufficiently large eligible $h$ the test succeeds by $W$. Uniformly over the choices above,

~~~math
 \boxed{\displaystyle
   \frac{d_h}{H_h}(\Lambda-\ln W)
       \le r_h\le
   \left\lceil\frac{d_h}{H_h}(\Lambda+8\ln(5W))\right\rceil .}         \tag{6}
~~~

In particular,

~~~math
             r_h=\frac{d_h h^3\ln 2}{H_h}\big(1+O(h^{-2})\big).
                                                                         \tag{7}
~~~

The same transition window works for the earliest success over all allowed lists and prescriptions, or for the first width by which each prescription has a solution of its own.

Indeed $H_h\gg(\ln h/h)^3$ by the [degree bound](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) and $d_h\le 2^h$. Hence the upper endpoint in (6) lies below $W$. Below the lower endpoint the last coordinate must be zero by Theorem 1. By (5), every $g_\ell\ge H_h$, so at or above the upper endpoint and through $W$,

~~~math
     m_\ell\ge bH_h-d_h\Lambda
              \ge 8d_h\ln(5W)\ge 3E+\ln(2|A|).
~~~

Apply (3) with $P=A\setminus B$. This proves (6). Since $\ln W=O(h)$ and $d_h/H_h\ge1$, the ceiling and both errors give (7).

For example, choose the same integer $2^{h^3}$ at every index. One may instead choose $2^{\lfloor h^3d_h/d_i\rfloor}$ at index $i$, so the quantities $d_i\ln M_\ell$ differ from $d_h\Lambda$ by at most $d_i\ln 2$. The first width remains in (6) even if all earlier coordinates must vanish.

## A product over retained indices

Use the eligible set $`K_*=\{h\in K:f_h\le(\ln 2)/500\}`$. At each such $h$ use any test from Theorem 2. At least the singleton list is available. Define

~~~math
           v_h=\frac{t_h r_h}{2^h h^3\ln 2}.
~~~

For any sufficiently late interval $[J,N]$ meeting $`K_*`$, let $k$ be its last eligible index and let $i$ be the kept predecessor of its first eligible index, assuming this predecessor is sufficiently late. Then

~~~math
   \boxed{\displaystyle
     \prod_{\substack{J\le h\le N\\h\in K_*}}
                    (1+v_h/4)
         \le (1+O(1/J))\frac{H_i}{H_k}
         \ll \left(\frac{N}{\ln N}\right)^3 .}                         \tag{8}
~~~

Indeed by (7) we have $v_h=(1+O(h^{-2}))t_hd_h/(n_hH_h)$. For consecutive eligible indices, the corresponding factor without the relative error is at most the ratio of the earlier measure in logarithms to the later one by (5). This also works with $i$ for the initial factor. Multiplying telescopes and the errors cost at most $\exp(O(\sum_{h\ge J}h^{-2}))$. The last inequality uses the same degree bound as for (6) and $H_i<0.4$.

The product from a fixed sufficiently late start stays bounded **if and only if** there is uniform exponential growth of the binary counts at the original prime bit length, as in the [first doubling theorem](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test).

To see this, a positive limiting $f_h$ gives $\sum_h u_h<\infty$ by [concatenation](a-binary-count-at-the-first-doubling-of-the-relation-length.md#charging-all-later-visits-to-the-first-doubling). Equation (4) then gives $H_h\ge f_h(1-3u_h/2)$ on late eligible indices, so $v_h=O(u_h)$ and the product is bounded. In the zero-rate case every sufficiently late kept index is eligible. By (4) and (7), $v_h\ge (1-O(h^{-2}))u_h$. The first doubling theorem gives divergence of the sum of $u_h$ there. Since $0\le u_h\le1$, the sum of $\ln(1+v_h/4)$ also diverges.

The bound (8) allows this logarithmic sum to grow as fast as order $\ln N$. The simultaneous count and the transition window alone do not give a uniform upper bound.
